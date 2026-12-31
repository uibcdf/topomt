"""Transfer inferred sections to a bent course and an oblique recess."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

from devtools.benchlab import bent_trench_coverage as bent
from devtools.benchlab import lateral_reference as lateral
from devtools.benchlab import terminal_recess, trench_recess
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.static_morphology_closeout import LINEAGE, _sum_volumes
from devtools.benchlab.trench_course_review import Course
from devtools.benchlab.trench_end_inference import (
    RADII,
    _point,
    _qualify_plane,
    _reprobe,
)
from devtools.benchlab.well_volume_partition import _verified_bounds
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._radius_lineage import _interval, _radius_cut
from topomt.dfnd.core.probe_regions import dot, sub
from topomt.dfnd.core.section_partition import SectionAtlas, integer_plane
from topomt.dfnd.feature_depth import _parent

PROTOCOL = 'eeee2f113dc4aeaa21e573f5c3ba8526d9cc105ab855ea735366812989e94fa8'
SCALE = F(5, 4)
PITCH = trench_recess.PITCH
SHIFT = PITCH / 8
CHANGED_SITE = point((PITCH, 3 * PITCH, -3 * PITCH))
Point = tuple[F, F, F]
Plane = tuple[Point, F]


def transform(p: Point) -> Point:
    """Apply the exact 3–4–5 similarity used to build the oblique input."""
    x, y, z = p
    return point(((3 * x - 4 * y) / 4, (4 * x + 3 * y) / 4, SCALE * z))


def candidate_planes(
    centers: list[Point],
    open_side: list[Point],
    enclosed: list[Point],
    normals: list[Point],
) -> list[Plane]:
    """Use strictly separated witness projections to propose source layers."""
    result: set[Plane] = set()
    for normal in normals:
        for sign in (-1, 1):
            direction = point([sign * v for v in normal])
            lo = max(dot(direction, p) for p in open_side)
            hi = min(dot(direction, p) for p in enclosed)
            layers = {dot(direction, p) for p in centers}
            result.update((direction, layer) for layer in layers if lo < layer < hi)
    return sorted(result)


def _opening_frame(model, graph, opening):
    positions = {a.source_id: a.center for a in model.atoms}
    patches = set(opening['patch_ids'])
    vertices = {
        positions[i]
        for row in graph['patches']
        if row['id'] in patches
        for i in row['atom_indices']
    }
    planes = [(point(h[:3]), F(h[3])) for h in domain_planes(model)]
    carriers = [(n, b) for n, b in planes if all(dot(n, p) == b for p in vertices)]
    if not vertices or len(carriers) != 1:
        raise ValueError('Expected one supporting hull face for the original mouth')
    ((normal, _),) = carriers
    directions = set()
    for n, _ in planes:
        if dot(n, normal) == 0:
            primitive, _ = integer_plane(n, F(0))
            sign = 1 if next(v for v in primitive if v) > 0 else -1
            directions.add(point([sign * v for v in primitive]))
    return normal, sorted(directions)


def _parent_capture(model):
    topo, raw = terminal_recess._capture(model, 'python')
    graph = topo.dfnd.dfn.region_graph
    (opening,) = graph['openings']
    (parent,) = [
        f
        for f in topo.values()
        if getattr(f, 'component_id', None) == f'WET-{opening["component_id"]}'
        and f.feature_type != 'mouth'
    ]
    return topo, raw, graph, opening, parent


def _end_cut(model, topo, parent, opening, path):
    course = Course(path)
    before, after = [course._at(k * model.probe) for k in (F(1, 2), F(3, 2))]
    secant = sub(after, before)
    scale = max(map(abs, secant))
    at = point([F(round(4096 * v), 4096) for v in course._at(model.probe)])
    if not scale or not point_is_free(model, at):
        return dict(status='unresolved_station')
    normal = point([round(8 * v / scale) for v in secant])
    support = [dot(normal, sub(p, at)) for p in (before, after)]
    if not support[0] < 0 < support[1]:
        return dict(status='unresolved_crossing')
    routes = [[p, point((*p[:2], model.domain.upper[2]))] for p in (before, after)]
    direct = [segment_is_free(model, a, b) for a, b in routes]
    located = []
    for witness, _ in routes:
        (sample,) = topo.get_probe_access_profile(
            puw.quantity(list(witness), 'nm'), backend='python'
        )['samples']
        located.append(
            sample['feature_id'] == parent.feature_id
            and sorted(sample['openings'] or {}) == [opening['id']]
        )
    cut = topo.get_feature_section_partition(
        parent.feature_id, puw.quantity(list(at), 'nm'), normal
    )
    return dict(
        status=cut['status'],
        opening_groups=[g['opening_ids'] for g in cut['remaining_components']],
        position_nm=list(map(str, at)),
        normal=list(map(str, normal)),
        direct_to_roof=direct,
        locate_original_mouth=located,
        witnesses_nm=[[list(map(str, p)) for p in route] for route in routes],
    )


def bent_study() -> dict:
    """Check two end sections on the previously inferred bent course."""
    model = bent.trench.fixture()
    archive = _read(bent.CASE / 'course_v1.json.gz', bent.COURSE)
    path = [_point(p) for p in archive['original']['path_nm']]
    if not all(segment_is_free(model, a, b) for a, b in pairwise(path)):
        raise ArithmeticError('The inferred route no longer has all-atom clearance')
    topo, raw, _, opening, parent = _parent_capture(model)
    state, registry = _state(topo, raw), topo.to_records()
    if state != archive['state']:
        raise ArithmeticError('The bent-trench capture changed')
    ends = [
        _end_cut(model, topo, parent, opening, p) for p in (path, list(reversed(path)))
    ]
    if state != _state(topo, raw) or registry != topo.to_records():
        raise ArithmeticError('The section probes changed the base capture')
    return dict(
        case='bent',
        model_sha256=model.digest,
        state=state,
        parent=parent.feature_id,
        opening=opening['id'],
        ends=ends,
        course_sha256=bent.COURSE,
        shapes=sorted({row['shape'] for row in archive['original']['runs']}),
    )


def _models() -> tuple[Model, Model, Model]:
    original = trench_recess.fixture('lateral', RADII[0])
    (moved,) = [a for a in original.atoms if a.center == CHANGED_SITE]
    shifted = replace(moved, center=point((*CHANGED_SITE[:2], CHANGED_SITE[2] + SHIFT)))
    irregular = replace(
        original,
        atoms=tuple(shifted if a == moved else a for a in original.atoms),
        source_sha256=PROTOCOL,
    )
    atoms = tuple(
        replace(a, center=transform(a.center), radius=SCALE * a.radius)
        for a in irregular.atoms
    )
    ends = [sorted({a.center[i] for a in atoms}) for i in range(3)]
    bound = Box(point([axis[0] for axis in ends]), point([axis[-1] for axis in ends]))
    transformed = replace(
        irregular, atoms=atoms, domain=bound, probe=SCALE * original.probe
    ).with_center_hull()
    if set(transformed.domain.vertices) != {
        transform(v) for v in original.domain.vertices
    }:
        raise ArithmeticError(
            'The modified source did not preserve the transformed hull'
        )
    return original, irregular, transformed


def _independent(original, irregular):
    points = lateral.positions()
    neck = points['neck'][1]
    closed = replace(irregular, probe=RADII[-1])
    if (
        abs(CHANGED_SITE[1] - neck) != PITCH
        or lateral.area(RADII[-1], 'neck').upper != 0
    ):
        raise ArithmeticError('The unchanged neck plane is not independently covered')
    if not all(
        segment_is_free(irregular, a, b)
        for a, b in pairwise(trench_recess.approaches('lateral')[0])
    ):
        raise ArithmeticError(
            'The irregular recess lost its independently clear approach'
        )
    if not all(point_is_free(closed, points[k]) for k in ('middle', 'recess')):
        raise ArithmeticError('A fixed interior or open-course point does not fit')
    # Every distal exterior tile is covered from its original lattice point.
    # The only changed floor tile includes the perpendicular displacement.
    positions = {a.center for a in original.atoms}
    grids = [
        sorted({a.center[i] for a in original.atoms if a.center[1] >= neck})
        for i in range(3)
    ]
    if any(b - a != PITCH for grid in grids for a, b in pairwise(grid)):
        raise ArithmeticError('A distal wall grid no longer has the original pitch')
    changed = {
        a.source_id
        for a, b in zip(original.atoms, irregular.atoms, strict=True)
        if a != b
    }
    if (
        len(changed) != 1
        or PITCH**2 / 2 + SHIFT**2 >= (original.atoms[0].radius + RADII[-1]) ** 2
    ):
        raise ArithmeticError('The modified floor tile is not covered')
    for axis, values in enumerate(grids):
        for side in values[-1:] if axis == 1 else [values[0], values[-1]]:
            face_grid = [
                values if i != axis else [side] for i, values in enumerate(grids)
            ]
            if not set(product(*face_grid)) <= positions:
                raise ArithmeticError('A distal exterior grid is incomplete')
    original_trace = _read(
        lateral.CASE / 'lateral_radius_lineage_v1.json.gz', LINEAGE['lateral']
    )
    bounds = []
    for probe, record in zip(
        (RADII[0], RADII[-1]),
        (
            original_trace['levels'][0]['geometry']['rooms']['recess']['volume_nm3'],
            original_trace['levels'][-1]['geometry']['recess']['volume_nm3'],
        ),
        strict=True,
    ):
        allowance = 4 * (original.atoms[0].radius + probe) ** 2 * SHIFT
        lo, hi = map(F, record)
        bounds.append((SCALE**3 * (lo - allowance), SCALE**3 * (hi + allowance)))
    return points, bounds


def _enclosure_samples(topo, parent):
    data = topo.dfnd
    _, comp = _parent(data, parent)
    baseline = _radius_cut(data)
    samples = []
    for probe in (SCALE * r for r in RADII[1:]):
        larger = _reprobe(topo, probe)
        high = _radius_cut(larger.dfnd)
        lineage = _interval(high, baseline, data, 'python')
        if not lineage['regions']['complete'] or not lineage['openings']['complete']:
            raise ArithmeticError('Incomplete inclusions in the recess control')
        ids = {
            r['larger_id']
            for r in lineage['regions']['links']
            if r['smaller_id'] == comp['id']
        }
        open_side = [r for r in high['regions'] if r['id'] in ids and r['opening_ids']]
        closed = [r for r in high['regions'] if r['id'] in ids and not r['opening_ids']]
        samples.append(
            dict(
                probe_nm=str(probe),
                open_ids=[r['id'] for r in open_side],
                enclosed_ids=[r['id'] for r in closed],
            )
        )
        if closed:
            break
    high_graph = larger.dfnd.dfn.region_graph

    def witnesses(regions):
        return [
            _point(high_graph['nodes'][i]['witness_nm'])
            for r in regions
            for i in r['region_ids']
        ]

    return larger, probe, samples, closed, witnesses(open_side), witnesses(closed)


def _qualify_candidates(model, network, probe, candidates):
    base_atlas = SectionAtlas(network, float(model.probe))
    high_atlas = SectionAtlas(network, float(probe))
    trials = []
    for normal, offset in candidates:
        station = point([v * offset / dot(normal, normal) for v in normal])
        trials.append(
            dict(normal=list(map(str, normal)), offset_nm=str(offset))
            | _qualify_plane(base_atlas, high_atlas, model, station, normal)
        )
    return trials


def _measure_extent(topo, parent, opening, larger, room, plane):
    partition = topo.get_feature_section_partition(
        parent.feature_id,
        puw.quantity(list(_point(plane['position_nm'])), 'nm'),
        _point(plane['normal']),
        include_volumes=True,
    )
    exposed = [
        p
        for p in partition['remaining_components']
        if p['opening_ids'] == [opening['id']]
    ]
    distal = [p for p in partition['remaining_components'] if not p['opening_ids']]
    if (
        len(exposed) != 1
        or len(distal) != 1
        or len(partition['remaining_components']) != 2
    ):
        return None
    initial = _sum_volumes([partition['parts'][i] for i in distal[0]['part_ids']])
    (child,) = [f for f in larger.values() if f.component_id == f'WET-{room["id"]}']
    final = _verified_bounds(larger.get_feature_center_volume(child.feature_id))
    return initial, final, child.feature_id


def oblique_study() -> dict:
    """Locate the detached descendant and infer the oblique neck plane."""
    original, irregular, model = _models()
    topo, raw, graph, opening, parent = _parent_capture(model)
    state, registry = _state(topo, raw), topo.to_records()
    _, directions = _opening_frame(model, graph, opening)
    larger, probe, samples, closed, open_points, enclosed_points = _enclosure_samples(
        topo, parent
    )
    result = dict(
        case='oblique',
        model_sha256=model.digest,
        state=state,
        parent=parent.feature_id,
        original_mouth=opening['id'],
        samples=samples,
    )
    if len(closed) != 1 or not open_points:
        return dict(result, status='unsupported_descendants')
    (room,) = closed
    candidates = candidate_planes(
        [a.center for a in model.atoms], open_points, enclosed_points, directions
    )
    if len(candidates) > 16:
        return dict(result, status='section_budget', proposed=len(candidates))
    trials = _qualify_candidates(model, topo.dfnd.network, probe, candidates)
    result['candidates'] = trials
    selected = [r for r in trials if r['status'] == 'candidate']
    if len(selected) != 1:
        return dict(result, status='unresolved_cut')
    (plane,) = selected
    extent = _measure_extent(topo, parent, opening, larger, room, plane)
    if extent is None:
        return dict(result, status='unresolved_base_extent')
    initial, final, child_id = extent
    # Read the source-derived reference only after proposing and measuring the cut.
    points, bounds = _independent(original, irregular)
    reference_position = transform(points['neck'])
    normal = _point(plane['normal'])
    if state != _state(topo, raw) or registry != topo.to_records():
        raise ArithmeticError('The inference changed the original capture')
    return dict(
        result,
        status='measured',
        selected=plane,
        descendant=child_id,
        reference_plane_matches=normal == point((-4, 3, 0))
        and dot(normal, reference_position) == F(plane['offset_nm']),
        reference_volumes_include_measurements=probe == SCALE * RADII[-1]
        and all(
            lo <= x <= y <= hi
            for (x, y), (lo, hi) in zip((initial, final), bounds, strict=True)
        ),
        base_nm3=list(map(str, initial)),
        enclosed_nm3=list(map(str, final)),
        reference_bounds_nm3=[list(map(str, interval)) for interval in bounds],
    )


def main() -> None:
    """Regenerate one transferred control under the reserved protocol."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=('bent', 'oblique'))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a fresh destination')
    source = bent.trench.ROOT / 'devguide/DFND/trench_irregular_transfer_protocol.md'
    if sha256(source.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The reserved transfer protocol changed')
    study = bent_study if args.case == 'bent' else oblique_study
    _write(
        args.output,
        dict(
            study(),
            schema='topomt.benchlab.trench-irregular-transfer/1',
            protocol_sha256=PROTOCOL,
        ),
    )


if __name__ == '__main__':
    main()
