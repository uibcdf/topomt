"""Measure a local inset without choosing a global axis for a folded mouth."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.bent_course_recovery import _receive
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.catalog_topology import PDBS, read_reference
from devtools.benchlab.folded_course_transfer import FRAMES, swept_margin
from devtools.benchlab.folded_mouth_frames import _archive_path, free_edge
from devtools.benchlab.local_wet_shape import ZERO, wall_band
from devtools.benchlab.wall_rays import along, hull_distance
from devtools.benchlab.well_collar import build_network
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import contains
from topomt.dfnd._channel_geometry import squared
from topomt.dfnd.core.probe_regions import dot, sub

Point = tuple[F, F, F]


def inward(p: Point, center: Point, edge: Point) -> Point:
    """Project the vector to an interior reference perpendicular to the fold."""
    delta = sub(center, p)
    if not any(edge):
        raise ValueError('Expected a nonzero edge')
    ray = along(delta, edge, -dot(delta, edge) / dot(edge, edge))
    if not any(ray):
        raise ValueError('The reference point lies on the edge line')
    return ray


def _span(model, a, b, witness):
    direction = sub(b, a)
    t = dot(sub(witness, a), direction) / dot(direction, direction)
    if along(a, direction, t) != witness:
        raise ValueError('Expected a point on the edge')
    bounds = []
    for collection in free_edge(model, a, b):
        found = [(lo, hi) for lo, hi in collection if lo < t < hi]
        if len(found) != 1:
            raise ValueError('The witness needs a unique free edge interval')
        bounds.append(found[0])
    (lo, hi), (outer_lo, outer_hi) = bounds
    if not outer_lo <= lo < t < hi <= outer_hi:
        raise ArithmeticError('Inconsistent free interval enclosures')
    size = _sqrt(dot(direction, direction), 96)
    width = ((hi - lo) * size.lower, (outer_hi - outer_lo) * size.upper)
    band = [along(a, direction, lo + q * (hi - lo)) for q in (F(1, 4), F(3, 4))]
    if not lo + (hi - lo) / 4 < t < hi - (hi - lo) / 4:
        raise ValueError('The witness must belong to the middle band')
    return width, band


def side_wall(model: Model, origin: Point, ray: Point) -> dict | None:
    """Cross-check a first-wall enclosure by distances to two finite segments."""
    bounds = wall_band(model, origin, origin, ZERO, ray)
    if bounds is None:
        return None
    size = _sqrt(dot(ray, ray), 96)
    if size.lower <= 0 or bounds[0] <= 0:
        return None
    near = along(origin, ray, bounds[0] / size.upper)
    far = along(
        origin, ray, min(hull_distance(model, origin, ray), bounds[1] / size.lower)
    )
    candidates = []
    for atom in model.atoms:
        radius2 = (atom.radius + model.probe) ** 2
        foot = _closest(atom.center, origin, near)
        gap = squared(atom.center, foot) - radius2
        if gap < 0 or (gap == 0 and foot != near):
            raise ArithmeticError('Premature contact before the lower bound')
        if squared(atom.center, _closest(atom.center, origin, far)) <= radius2:
            candidates.append(atom.source_id)
    if not candidates:
        raise ArithmeticError('No wall reached by the upper bound')
    return dict(distance_nm=list(map(str, bounds)), candidates=sorted(candidates))


def measure(
    model: Model, a: Point, b: Point, witness: Point, chord: list[Point], center: Point
) -> dict:
    """Certify a connected strip, a translated crossing and two-sided width."""
    edge = point(sub(b, a))
    ray = inward(witness, center, edge)
    if not all(contains(model.domain, p) for p in (a, b, *chord)):
        raise ValueError('The original carriers must lie in the closed hull')
    width, (left, right) = _span(model, a, b, witness)
    result: dict = dict(
        status='unresolved_depth',
        boundary_width_nm=list(map(str, width)),
        direction=list(map(str, ray)),
        band_nm=[list(map(str, x)) for x in (left, right)],
    )
    depth = wall_band(model, left, right, ZERO, ray)
    if depth is None or depth[0] <= 0:
        return result
    size = _sqrt(dot(ray, ray), 96)
    result.update(depth_nm=list(map(str, depth)), status='unresolved_sweep')
    start, stop = chord
    edges = ((left, right), (start, stop), (witness, start), (witness, stop))
    planes = domain_planes(model)
    for halvings in range(9):
        step = depth[0] / (2 ** (halvings + 1) * size.upper)
        translated = {p: along(p, ray, step) for pair in edges for p in pair}
        if any(dot(h[:3], p) >= h[3] for p in translated.values() for h in planes):
            continue
        # Translated edges remain parallel. Check the interiors of the
        # connecting quadrilaterals, including every intermediate inset.
        power = min(
            swept_margin(model, u, v, translated[u], translated[v])[0] for u, v in edges
        )
        if power <= 0:
            continue
        inner = translated[witness]
        result.update(
            status='unresolved_width',
            halvings=halvings,
            inset_nm=[str(step * size.lower), str(step * size.upper)],
            swept_power_lower_nm2=str(power),
            station_nm=list(map(str, inner)),
        )
        sides = [side_wall(model, inner, v) for v in (point(sub(a, b)), edge)]
        result['side_walls'] = sides
        if all(sides):
            full = [
                sum(F(side['distance_nm'][i]) for side in sides if side) for i in (0, 1)
            ]
            result.update(status='measured', width_at_inset_nm=list(map(str, full)))
        break
    return result


def study() -> dict:
    """Replay the two crease witnesses and check the larger probe on those edges."""
    source = FRAMES.read_bytes()
    folded, planar = json.loads(gzip.decompress(source))['profiles']
    reference = read_reference('edge_cavity')
    base, larger = [
        catalog_hull_model(PDBS['edge_cavity'], reference, x)
        for x in reference['profiles']
    ]
    if (folded['model_sha256'], planar['model_sha256']) != (
        base.digest,
        larger.digest,
    ) or planar['folds']:
        raise ValueError('Original two-probe chart identities required')
    topo, _, graph, component, _ = _receive(build_network(base), base)
    (parent,) = topo.get_features(by='type', value='pocket')
    (oid,) = component['opening_ids']
    if oid != folded['opening']:
        raise ArithmeticError('The original opening was not recovered')
    contacts = topo.get_feature_atom_contacts(parent.feature_id)
    vertices = base.domain.vertices
    center = point([sum(xs) / len(xs) for xs in zip(*vertices, strict=True)])
    atoms = {atom.source_id: atom.center for atom in base.atoms}
    sections = []
    for entry in folded['folds']:
        for pid in entry['patch_ids']:
            if pid not in graph['openings'][oid - 1]['patch_ids'] or not set(
                entry['edge_atoms']
            ).issubset(graph['patches'][pid]['atom_indices']):
                raise ArithmeticError('The fold lost its original carrier')
        a, b = (atoms[i] for i in entry['edge_atoms'])
        witness = point(list(map(F, entry['witness_nm'])))
        chord = [point(list(map(F, x))) for x in entry['face_points_nm']]
        data = measure(base, a, b, witness, chord, center)
        if 'station_nm' in data:
            station = point(list(map(F, data['station_nm'])))
            shift = sub(station, witness)
            start, stop = chord
            path = [
                start,
                along(start, shift, F(1)),
                station,
                along(stop, shift, F(1)),
                stop,
            ]
            data.update(_archive_path(topo, parent.feature_id, oid, path))
        data.update(
            edge_atoms=entry['edge_atoms'],
            patch_ids=entry['patch_ids'],
            closed_at_larger_probe=not free_edge(larger, a, b)[1],
        )
        sections.append(data)
    return dict(
        schema='topomt.benchlab.fold-sections/1',
        source_sha256=sha256(source).hexdigest(),
        model_sha256=base.digest,
        control_sha256=larger.digest,
        opening=folded['opening'],
        parent=parent.feature_id,
        support_atom_indices=contacts['support_atom_indices'],
        wall_atom_indices=contacts['wall_atom_indices'],
        contactable_atom_indices=contacts['contactable_atom_indices'],
        sections=sections,
    )


if __name__ == '__main__':
    print(json.dumps(study(), sort_keys=True, indent=2))
