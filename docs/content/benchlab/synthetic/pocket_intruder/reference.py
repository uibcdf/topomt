"""Replay the exact geometry certificates for the paired argon walls."""

import json
from collections import defaultdict
from dataclasses import dataclass, replace
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

from devtools.reference_validator.model import (
    Atom,
    Box,
    Model,
    Tetrahedron,
    decode_point,
    decode_scalar,
    point,
)
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import (
    _squared,
    point_is_free,
    segment_is_free,
)
from devtools.reference_validator.verify.polytope import _cross, _evaluate
from devtools.reference_validator.verify.power_cells import _parts
from devtools.verify_closed_shell_wall_cover import _check_partition

_CATALOG = Path(__file__).resolve().parents[5] / 'topomt/data/synthetic'
VARIANTS = ('open', 'sealed')
PDBS = {name: _CATALOG / f'pocket_intruder_{name}.pdb' for name in VARIANTS}
PDB_SHA256 = {
    'open': 'ccef492f1f678fd10f337cdd3d07899e0b7a1855b6a95a73b69613682e81c99d',
    'sealed': '6777df03e9f216fe53bdd2743c5eb10e07dcf3e9705fc16b305155fef14c7c00',
}
_ARCHIVE = Path(__file__).with_name('artifacts') / 'reference_v1.zip'
_ARCHIVE_SHA256 = '4e544e751d62e786f5b42d18011ce6af22aea7c1a68831a97e957c829fdf6916'
_LENGTH_TOLERANCE_NM = Fraction('1e-14')
PROBE_ANGSTROMS = 1.4
ORIGIN = point((0, 0, 0))
RAY_END_NM = point((Fraction('-0.12'), 2, Fraction('0.12')))


@dataclass(frozen=True)
class WallReference:
    """Certified topology of one finite hull and its all-atom steric model."""

    model: Model  # The box encloses both the center hull and the ray witness.
    faces: dict[tuple[int, int, int], tuple[int, int, int, int]]
    covered_leaves: int
    opening_faces: frozenset[tuple[int, int, int]]
    escapes_along_ray: bool

    @property
    def regions(self) -> int:
        """Return the region count proved by a common connection to the origin."""
        return 1

    @property
    def openings(self) -> int:
        """Return the count proved by joining the available outer-face pieces."""
        return int(bool(self.opening_faces))


def _steric_model(variant, stored):
    raw = PDBS[variant].read_bytes()
    digest = sha256(raw).hexdigest()
    if digest != PDB_SHA256[variant] or digest != stored['source_sha256']:
        raise ValueError('PDB and reference input identities differ')
    if stored['length_unit'] != 'nm' or stored['contact_policy'] != 'strict':
        raise ValueError('Unexpected length unit or contact policy')
    atoms = tuple(
        Atom(a['source_id'], decode_point(a['center']), decode_scalar(a['radius']))
        for a in stored['atoms']
    )
    rows = [row for row in raw.decode().splitlines() if row.startswith('HETATM')]
    for atom, row in zip(atoms, rows, strict=True):
        xyz = [Fraction(row[i : i + 8]) / 10 for i in (30, 38, 46)]
        if (
            atom.source_id + 1 != int(row[6:11])
            or row[76:78].strip() != 'AR'
            or abs(atom.radius - Fraction('0.188')) > _LENGTH_TOLERANCE_NM
            or any(abs(a - b) > _LENGTH_TOLERANCE_NM for a, b in zip(atom.center, xyz))
        ):
            raise ValueError('Archived atom differs from the argon PDB model')
    if [a.source_id for a in atoms] != list(range(len(atoms))):
        raise ValueError('Expected contiguous source indices')
    probe = decode_scalar(stored['probe'])
    if abs(probe - Fraction('0.14')) > _LENGTH_TOLERANCE_NM:
        raise ValueError('Expected a 1.4 Å probe')
    extents = tuple(zip(ORIGIN, RAY_END_NM, *(a.center for a in atoms)))
    box = Box(point(tuple(map(min, extents))), point(tuple(map(max, extents))))
    return Model(atoms, probe, box, digest, interpretation='received_binary64_nm')


def _checked_faces(model, records):
    centers = tuple(a.center for a in model.atoms)
    faces = {}
    for record in records:
        i, j, k = record['source_ids']
        a, b, c = (centers[v] for v in (i, j, k))
        u = tuple(y - x for x, y in zip(a, b))
        v = tuple(y - x for x, y in zip(a, c))
        face = (i, j, k)
        plane = tuple(int(x) for x in record['coefficients'])
        if face != tuple(sorted(set(face))) or face in faces or not any(_cross(u, v)):
            raise ValueError('Invalid triangular hull facet')
        if len(plane) != 4 or _evaluate(plane, ORIGIN) >= 0:
            raise ValueError('The origin must be strictly inside every facet plane')
        if any(_evaluate(plane, centers[q]) != 0 for q in face) or any(
            _evaluate(plane, x) >= 0 for q, x in enumerate(centers) if q not in face
        ):
            raise ValueError('Facet does not strictly support exactly three centers')
        faces[face] = plane
    # Every checked triangle is an actual hull facet. Euler's upper bound is
    # attained, so this inventory exhausts the facets of the center hull.
    if len(faces) != 2 * len(centers) - 4:
        raise ValueError('The triangular facet inventory is incomplete')
    return faces


def _midpoint(a, b):
    return point([(x + y) / 2 for x, y in zip(a, b)])


def _covered_layer(model, faces, proof):
    scale = Fraction(proof['scale'])
    if not 0 < scale < 1:
        raise ValueError('Expected a scaled inner hull')
    lengths2 = [_squared(ORIGIN, a.center) for a in model.atoms]
    projection2 = min(
        length - (a.radius + model.probe) ** 2
        for length, a in zip(lengths2, model.atoms)
    )
    if scale**2 * max(lengths2) >= projection2:
        raise ValueError('Free chords from the origin are unresolved')

    paths = defaultdict(list)
    for face_index, path, owner in proof['records']:
        if not 0 <= face_index < len(faces) or not 0 <= owner < len(model.atoms):
            raise ValueError('Invalid layer face or covering atom')
        if any(type(child) is not int or child not in range(4) for child in path):
            raise ValueError('Invalid layer subdivision path')
        a, b, c = (model.atoms[i].center for i in faces[face_index])
        for child in path:
            ab, bc, ca = _midpoint(a, b), _midpoint(b, c), _midpoint(c, a)
            a, b, c = ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))[child]
        inner = [point([scale * x for x in p]) for p in (a, b, c)]
        atom = model.atoms[owner]
        distance2 = max(_squared(p, atom.center) for p in (a, b, c, *inner))
        if distance2 >= (atom.radius + model.probe) ** 2:
            raise ValueError('A layer leaf is not covered by its expanded ball')
        paths[face_index].append(path)
    for partition in paths.values():
        _check_partition(partition)
    return paths.keys()


def _checked_cap(model, face, plane, certificate):
    domain = Tetrahedron((ORIGIN, *(model.atoms[i].center for i in face)))
    axes = tuple(zip(*domain.vertices))
    lo, hi = tuple(map(min, axes)), tuple(map(max, axes))
    atoms = []
    for atom in model.atoms:
        nearest = tuple(max(a, min(b, v)) for a, b, v in zip(lo, hi, atom.center))
        if _squared(nearest, atom.center) <= (atom.radius + model.probe) ** 2:
            atoms.append(atom)
    cap = replace(model, atoms=tuple(atoms), domain=domain)
    receipt = CheckedTopology(cap, certificate).result
    if receipt['n_components'] != 1 or not point_is_free(cap, ORIGIN):
        raise ValueError('Cap free space does not resolve to the origin region')
    nodes = [decode_point(row) for row in receipt['nodes']]
    on_face = {i: x for i, x in enumerate(nodes) if _evaluate(plane, x) == 0}
    edges = [
        (on_face[i], on_face[j])
        for i, j in receipt['edges']
        if i in on_face and j in on_face
    ]
    return on_face.values(), edges


def _certify(archive, variant):
    stored = json.loads(archive.read(f'{variant}/model.json'))
    model = _steric_model(variant, stored)
    if not point_is_free(model, ORIGIN):
        raise ValueError('The common origin is obstructed')
    faces = _checked_faces(model, stored['domain']['certificate']['facets'])
    layer = json.loads(archive.read(f'{variant}/layer.json'))
    covered = _covered_layer(model, list(faces), layer)
    opening_faces = set()
    ids, edges = {}, []
    for i, (face, plane) in enumerate(faces.items()):
        if i in covered:
            continue
        cap = json.loads(archive.read(f'{variant}/cap-{i}.json'))
        nodes, links = _checked_cap(model, face, plane, cap)
        if nodes:
            opening_faces.add(face)
        for x in nodes:
            ids.setdefault(x, len(ids))
        edges.extend((ids[a], ids[b]) for a, b in links)
    # Exact shared vertices on the rim join the outer-face pieces. Requiring
    # this connected graph makes the one-opening conclusion independent of
    # whether other valid joins could use different representatives.
    if len(_parts(list(ids.values()), edges)) != int(bool(ids)):
        raise ValueError('One connected hull opening has not been established')
    if RAY_END_NM[1] <= max(a.center[1] + a.radius + model.probe for a in model.atoms):
        raise ValueError('The ray endpoint does not clear every expanded atom')
    return WallReference(
        model,
        faces,
        len(layer['records']),
        frozenset(opening_faces),
        segment_is_free(model, ORIGIN, RAY_END_NM),
    )


def certify_pair() -> dict[str, WallReference]:
    """Check the frozen pair, its complete hulls, and finite topology."""
    payload = _ARCHIVE.read_bytes()
    if sha256(payload).hexdigest() != _ARCHIVE_SHA256:
        raise ValueError('The reference bundle differs from the frozen v1 input')
    with ZipFile(BytesIO(payload)) as archive:
        result = {name: _certify(archive, name) for name in VARIANTS}
    opened, sealed = (result[name] for name in VARIANTS)
    if (
        opened.model.atoms != sealed.model.atoms[:-1]
        or opened.model.probe != sealed.model.probe
    ):
        raise ValueError('The frozen pair must differ by exactly one appended atom')
    intruder = sealed.model.atoms[-1].center
    if all(_evaluate(plane, intruder) <= 0 for plane in opened.faces.values()):
        raise ValueError('The added center must extend the open wall hull')
    return result
