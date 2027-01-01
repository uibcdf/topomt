"""Certify disconnected interiors and the openings owned by each region."""

import argparse
import json
from dataclasses import dataclass, fields, replace
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from scipy.spatial import ConvexHull

from devtools.benchlab.depression_sections import models
from devtools.benchlab.layer_positions import PROBES, disk_squared, positions, septum
from devtools.benchlab.layer_positions import landmarks as measure
from devtools.benchlab.shell_proposal import propose
from devtools.benchlab.shell_reference import bracket, probe_nm
from devtools.benchlab.synthetic_inventory import CATALOG
from devtools.benchlab.synthetic_profiles import RECORD
from devtools.reference_validator.center_hull import _normal, _seed
from devtools.reference_validator.hull_model import CenterSource, HullLimits
from devtools.reference_validator.model import (
    Box,
    HullDomain,
    Model,
    decode_point,
    encode_scalar,
    point,
    record_digest,
)
from devtools.reference_validator.power_contracts import PowerLimits, domain_planes
from devtools.reference_validator.verify.geometry import _squared, contains
from devtools.reference_validator.verify.polytope import (
    _canonical,
    _det,
    _dot,
    _encode_plane,
    _evaluate,
)
from devtools.reference_validator.verify.power_cells import _locate, check

SCHEMA = 'topomt.benchlab.layer-topology/1'
LOCAL_SCHEMA = 'topomt.benchlab.layer-landmarks/1'


def _fixed(profile):
    # Every ceiling is fixed, including the inherited local intersection limits.
    for f in fields(profile):
        value = getattr(profile, f.name)
        if type(value) is not int or value != f.default:
            raise ValueError('The catalogue proof budget is fixed')


@dataclass(frozen=True)
class _HullBudget(HullLimits):
    """Extend only the source count and the triangular incidence path."""

    max_centers: int = 520
    max_triangular_facets: int = 680

    def __post_init__(self):
        _fixed(self)


@dataclass(frozen=True)
class _PowerBudget(PowerLimits):
    """Allow 520 complete owners with a bounded aggregate inventory."""

    max_atoms: int = 520
    max_total_vertices: int = 20000
    max_clip_steps: int = 640000

    def __post_init__(self):
        _fixed(self)


HULL = _HullBudget()
POWER = _PowerBudget()


def source(case: str, catalog: Path = CATALOG) -> Model:
    """Freeze the catalogue bytes in the same nm convention as the strict query."""
    if case not in PROBES:
        raise ValueError('Unknown layer case')
    row = json.loads(RECORD.read_text())['sources'][case]
    _, numeric = models(catalog / f'{case}.pdb', row['sha256'])
    if row['probe_A'] != 1.4 or numeric.probe != probe_nm(numeric, row['probe_A']):
        raise ValueError('Changed catalogue probe')
    return numeric


def triangular_hull(model: Model) -> Model:
    """Check a candidate triangle list against the original exact site set."""
    if len(model.atoms) > HULL.max_centers:
        raise ValueError('Layer hull center budget exceeded')
    source = CenterSource.from_model(model)
    centers = dict(zip(source.source_ids, source.centers, strict=True))
    seed = _seed(centers)
    interior = point([sum(centers[i][k] for i in seed) / 4 for k in range(3)])
    records = {}
    weights = {}
    # Qhull supplies candidate triples only. The verifier independently
    # checks each side against all sites and requires closed facet incidence.
    for triangle in ConvexHull(source.centers).simplices:
        ids = sorted(source.source_ids[i] for i in triangle)
        a, b, c = (centers[i] for i in ids)
        n = _normal(a, b, c)
        if _dot(n, interior) > _dot(n, a):
            n = point(tuple(-x for x in n))
        plane = _canonical((*n, _dot(n, a)))
        if plane in records:
            raise ValueError('Expected distinct triangular facets')
        records[plane] = ids
        j = next(k for k in range(3) if n[k])
        weights[plane] = n[j] / plane[j]
    planes = sorted(records)
    if len(planes) > HULL.max_triangular_facets:
        raise ValueError('Layer hull facet budget exceeded')
    total = sum(weights.values())
    rank = next(
        list(ids)
        for ids in combinations(range(len(planes)), 3)
        if _det(*(planes[i][:3] for i in ids))
    )
    proof = dict(
        schema='topomt.reference-validator.hull-certificate/1',
        kind='center_hull',
        source_sha256=source.digest,
        affine_witness=seed,
        normal_rank_witness=rank,
        vertex_source_ids=sorted({i for t in records.values() for i in t}),
        facets=[
            dict(coefficients=_encode_plane(p), source_ids=records[p]) for p in planes
        ],
        positive_weights=[encode_scalar(weights[p] / total) for p in planes],
    )
    return model.with_center_hull(certificate=proof, hull_limits=HULL)


def domain(model: Model) -> Model:
    """Use the small general constructor or propose the larger triangular hull."""
    if len(model.atoms) <= 120:
        return model.with_center_hull(hull_limits=HULL)
    return triangular_hull(model)


def separator(model: Model) -> tuple[HullDomain, F]:
    """Prove coverage of every facet by inflated balls on a triangular shell."""
    hull = domain(model).domain
    if (
        not isinstance(hull, HullDomain)
        or len(hull.planes) != 2 * len(hull.vertices) - 4
    ):
        raise ValueError('Expected a triangulated source hull')
    centers = {a.source_id: a.center for a in model.atoms}
    limit = min((a.radius + model.probe) ** 2 for a in model.atoms)
    worst = F(0)
    for row in hull.to_record()['certificate']['facets']:
        u, v, w = (centers[i] for i in row['source_ids'])
        worst = max(worst, disk_squared(u, v, w))
    if worst > limit:
        raise ValueError('No proof of whole-face coverage')
    return hull, worst


def _layers(model, regions):
    origin = point((0, 0, 0))
    inner = []
    bounds = []
    for r in (F('0.9'), F('1.5')):
        atoms = tuple(a for a in model.atoms if _squared(origin, a.center) < r * r)
        hull, worst = separator(replace(model, atoms=atoms))
        if not contains(hull, origin) or (
            inner and not all(contains(hull, v) for v in inner[-1].vertices)
        ):
            raise ValueError('Layer hulls are not nested around the origin')
        inner.append(hull)
        bounds.append(
            dict(sites=len(atoms), faces=len(hull.planes), cover_squared_nm2=str(worst))
        )
    for region in regions:
        v = point(list(map(F, region['witness_nm'])))
        region['band'] = sum(not contains(h, v) for h in inner)
    return bounds


def certify(
    model: Model,
    *,
    positions: tuple = (),
    layers: bool = False,
    successors: list[dict] | None = None,
) -> dict:
    """Build and check the full domain and all cells before choosing witnesses."""
    if not isinstance(model.domain, Box) or len({a.radius for a in model.atoms}) != 1:
        raise ValueError('Expected a uniform input in its source box')
    hull = domain(model)
    proof = propose(hull, limits=POWER)
    checked = check(hull, proof, limits=POWER)
    if not checked['topology_complete'] or checked['boundary_status'] != 'resolved':
        raise ArithmeticError('The proof did not establish complete incidence')
    vertices = [decode_point(v) for v in checked['nodes']]
    boundary = {i for p in checked['boundary_patches'] for i in p['node_ids']}
    centers = {a.source_id: a.center for a in model.atoms}
    distance2: dict[tuple[F, F, F], F] = {}
    for row in proof['cells']:
        center = centers[row['atom_id']]
        for i in row['free_vertices']:
            v = decode_point(row['vertices'][i])
            q = _squared(v, center)
            if distance2.setdefault(v, q) != q:
                raise ArithmeticError('Tied owners give different clearances')

    def witness(nodes):
        # Squared distance to a cell owner is convex. Its maximum in
        # each free piece is reached on a supporting vertex of that piece.
        node = max(nodes, key=lambda i: distance2[vertices[i]])
        v = vertices[node]
        return dict(
            witness_nm=list(map(str, v)),
            hull='boundary' if node in boundary else 'interior',
            capacity_A=list(bracket(distance2[v], model.atoms[0].radius)),
        )

    patches = {p['patch_id']: p for p in checked['boundary_patches']}
    regions = []
    for region in checked['regions']:
        openings = []
        for key in region['boundary_patch_ids']:
            patch = patches.pop(key)
            if patch['region_id'] != region['region_id']:
                raise ArithmeticError('Crossed region and patch identities')
            planes = sorted({s['domain_plane_index'] for s in patch['face_supports']})
            openings.append(dict(**witness(patch['node_ids']), planes=planes))
        regions.append(
            dict(
                **witness(region['node_ids']),
                wall_sites=sorted(s['atom_id'] for s in region['cell_supports']),
                openings=openings,
            )
        )
    if patches:
        raise ArithmeticError('Unattributed boundary patches')
    ids = {r['region_id']: i for i, r in enumerate(checked['regions'])}
    landmarks = []
    for xyz in positions:
        p = point(xyz)
        hit = _locate(hull, proof, checked, p)
        state = hit['point_state']
        landmarks.append(
            dict(
                position_nm=list(map(str, p)),
                state=state,
                region=ids[hit['region_id']] if state == 'free' else None,
            )
        )
    owners = []
    for child in successors or ():
        witness_point = point(list(map(F, child['witness_nm'])))
        hit = _locate(hull, proof, checked, witness_point)
        if hit['point_state'] != 'free':
            raise ValueError('A successor witness is absent at the smaller probe')
        owners.append(ids[hit['region_id']])
    return dict(
        **(dict(next_owners=owners) if successors else {}),
        probe_nm=str(model.probe),
        input_box_model_sha256=model.digest,
        hull_sha256=hull.digest,
        plane_count=len(domain_planes(hull)),
        power_proof_sha256=record_digest(proof),
        cells=len(proof['cells']),
        vertices=sum(len(row['vertices']) for row in proof['cells']),
        edges=sum(len(row['edges']) for row in proof['cells']),
        landmarks=landmarks,
        separators=_layers(model, regions) if layers else [],
        regions=regions,
    )


def local_reference(case: str, catalog: Path = CATALOG) -> dict:
    """Check selected positions and whole separators without a global count."""
    model = source(case, catalog)
    hull = domain(model)
    planes = domain_planes(hull)
    samples = measure(case, model)
    for sample, p in zip(samples, positions(case), strict=True):
        side = max(_evaluate(plane, p) for plane in planes)
        sample['hull'] = (
            'outside' if side > 0 else 'interior' if side < 0 else 'boundary'
        )
    separators = []
    if case == 'onion_shells_3':
        free = [
            dict(witness_nm=r['position_nm']) for r in samples if r['free_in_space']
        ]
        separators = _layers(model, free)
        if [r['band'] for r in free] != [0, 1, 2] or any(
            r['hull'] != 'interior' for r in samples
        ):
            raise ArithmeticError(
                'Missing independent positions on opposite sides of the shells'
            )
    if case == 'two_chambers_septum':
        if any(
            samples[i]['hull'] != 'interior' or not samples[i]['free_in_space']
            for i in (0, 2)
        ):
            raise ArithmeticError('Missing interior on one side of the partition')
        separators = [septum(model)]
    return dict(
        schema=LOCAL_SCHEMA,
        case=case,
        pdb_sha256=model.source_sha256,
        probe_A=1.4,
        probe_nm=str(model.probe),
        atom_count=len(model.atoms),
        input_box_model_sha256=model.digest,
        hull_sha256=hull.digest,
        plane_count=len(planes),
        positions=samples,
        separators=separators,
        topology_complete=False,
    )


def reference(case: str) -> dict:
    """Return portable observations for exactly the declared probes."""
    model = source(case)
    cuts: list[dict] = []
    probes = PROBES[case]
    if tuple(sorted(set(probes))) != probes:
        raise ValueError('Expected increasing probe sizes')
    # A larger-probe connected region stays connected at the smaller
    # probe. One exact point therefore determines its unique predecessor.
    for p in reversed(probes):
        cut = certify(
            replace(model, probe=probe_nm(model, p)),
            positions=positions(case),
            layers=case == 'onion_shells_3',
            successors=cuts[-1]['regions'] if cuts else None,
        )
        cuts.append(dict(probe_A=p, **cut))
    return dict(
        schema=SCHEMA,
        case=case,
        pdb_sha256=model.source_sha256,
        hull_budget=HULL.to_record(),
        power_budget=POWER.to_record(),
        catalogue_positions=measure(case, model),
        septum=septum(model) if case == 'two_chambers_septum' else None,
        cuts=cuts[::-1],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=PROBES)
    parser.add_argument('--positions-only', action='store_true')
    args = parser.parse_args()
    print(
        json.dumps(
            (local_reference if args.positions_only else reference)(args.case), indent=2
        )
    )
