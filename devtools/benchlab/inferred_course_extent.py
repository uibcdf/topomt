"""Infer local shape windows before comparing with independent BenchLab references."""

import argparse
import gzip
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, groupby, pairwise
from pathlib import Path

from devtools.benchlab import bent_trench_coverage as coverage
from devtools.benchlab import bent_trench_sections as sections
from devtools.benchlab import bent_trench_width as trench
from devtools.benchlab import fixed_course_extent as fixed
from devtools.benchlab import local_wet_shape as local
from devtools.benchlab import trench_course_review as review
from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.mouth_frame import _rectangular_face
from devtools.benchlab.parent_shape_observations import (
    _bounds_for,
    _bundle,
    _roundtrip,
    _route_record,
    _span_groups,
)
from devtools.benchlab.partly_covered_groove import _box_margin
from devtools.benchlab.shallow_section_routes import _section
from devtools.benchlab.well_collar import _bounds
from devtools.benchlab.wet_route_and_lineage import _route_view
from devtools.benchlab.wet_support_selection import _atlas
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd.core.probe_regions import dot, sub

PROTOCOL = '1d293bcb1ca60a26933a36e9d9c7c56d083452d5fd7ffad063db670647cdb52b'
CASES = ('right_angle', 'oblique', 'transition')
Point = tuple[F, F, F]
REFERENCES = {
    'right_angle': '2d3a15c77afba4bdd6153020b8275499f4696b265dcf938db00f0ef0c4b8cc02',
    'oblique': '46e9b9e3568ae9d2f19dbffbba75a9c8daabd28ca0d30a4060acaa2406b6dc18',
}
REFERENCE_CASE = trench.ROOT / 'docs/content/benchlab/synthetic/tapered_oblique_trench'


def stable_spans(scales: dict) -> list[dict]:
    """Return contiguous measurement rows with conservative cross-scale support."""
    output = []
    for rows in zip(*(scales[str(s)]['spans'] for s in review.SCALES), strict=True):
        result = {k: rows[0][k] for k in ('start_nm', 'stop_nm', 'depth_nm')}
        if any(
            row[k] != result[k]
            for row in rows
            for k in ('start_nm', 'stop_nm', 'depth_nm')
        ):
            raise ValueError('Direction scales must refer to the same measurement span')
        result['shape'] = 'unresolved'
        labels = {row['shape'] for row in rows}
        blocked = sorted({row['status'] for row in rows} - {'measured'})
        if blocked:
            result.update(reason=blocked[0], scale_diagnostics=blocked)
        elif 'unresolved' in labels:
            result.update(reason='shape_intervals_overlap')
        elif len(labels) != 1:
            result.update(reason='shape_disagreement')
        else:
            directions = [point([F(x) for x in row['direction']]) for row in rows]
            if any(
                (projection := dot(a, b)) <= 0
                or 5 * projection**2 < 4 * dot(a, a) * dot(b, b)
                for a, b in combinations(directions, 2)
            ):
                result.update(reason='secant_direction_disagreement')
            else:
                result.update(shape=labels.pop(), reason=None)
                for key in ('width_nm', 'length_nm'):
                    result[key] = [
                        str(min(F(row[key][0]) for row in rows)),
                        str(max(F(row[key][1]) for row in rows)),
                    ]
        output.append(result)
    return output


def _model(case):
    if case == 'right_angle':
        return trench.fixture()
    if case == 'oblique':
        return fixed.oblique_fixture()
    return controls.fixture('transition')[0]


def _pocket_course(model):
    topo, raw = trench._capture(model, 'python')
    (parent,) = [f.feature_id for f in topo.values() if f.feature_type == 'pocket']
    (opening,) = topo.get_feature_depth_profile(parent)['openings']
    graph = topo.dfnd.dfn.region_graph
    (record,) = [row for row in graph['openings'] if row['id'] == opening]
    frame = _rectangular_face(model, graph, record['patch_ids'])
    if frame is None or frame[2] != (0, 0, -1):
        raise ValueError('The inferred course needs an upper planar mouth')
    route, pieces, vertices = _section(
        _atlas(model), frame[0], frame[2], model.probe / 2
    )
    if len(route) < 2 or not all(
        segment_is_free(model, a, b) for a, b in pairwise(route)
    ):
        raise ArithmeticError('The inferred course has insufficient all-atom support')
    base = dict(
        parent=parent,
        opening=opening,
        state=_state(topo, raw),
        free_section_pieces=pieces,
        section_vertices=vertices,
        route_check=_route_view(topo, parent, route),
    )
    return route, base


def scan(case: str) -> dict:
    """Report the inferred spans before introducing independent window geometry."""
    protocol = trench.ROOT / 'devguide/DFND/inferred_course_extent_protocol.md'
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The reserved inference protocol changed')
    model = _model(case)
    route, state = _pocket_course(model)
    spans = local._measure_spans(model, route, model.probe)
    replay = review._scale_replay(model, spans, route[0][2])
    stable = stable_spans(replay)
    runs = local._supported_runs(stable)
    return dict(
        schema='topomt.benchlab.inferred-course-extent/1',
        case=case,
        protocol_sha256=PROTOCOL,
        model_sha256=model.digest,
        path_nm=[list(map(str, p)) for p in route],
        **state,
        scales=replay,
        spans=stable,
        runs=runs,
        reasons=dict(Counter(row['reason'] for row in stable if row['reason'])),
    )


def _interval_length(spans):
    return sum((F(row['length_nm'][0]) for row in spans), F(0))


def _projections(evidence):
    spans = evidence['spans']
    measured = []
    for label, block in groupby(spans, key=lambda row: row['shape']):
        rows = list(block)
        if label == 'unresolved':
            continue
        width = max(F(row['width_nm'][1]) for row in rows)
        length = _interval_length(rows)
        measured.append(
            dict(
                shape=label,
                segments=len(rows),
                start_nm=rows[0]['start_nm'],
                stop_nm=rows[-1]['stop_nm'],
                length_lower_nm=str(length),
                width_upper_nm=str(width),
                qualified=length > width,
            )
        )
    windows = []
    for first, stop, label in _span_groups(spans, evidence['runs']):
        if label is None:
            continue
        start, end = spans[first]['start_nm'], spans[stop - 1]['stop_nm']
        delta = [F(end[i]) - F(start[i]) for i in (0, 1)]
        axis = max((0, 1), key=lambda i: abs(delta[i]))
        coords = [F(start[axis]), *(F(r['stop_nm'][axis]) for r in spans[first:stop])]
        compatible = abs(delta[0]) != abs(delta[1]) and all(
            (b - a) * delta[axis] >= 0 for a, b in pairwise(coords)
        )
        windows.append(
            dict(
                shape=label,
                axis=axis,
                monotone=compatible,
                bounds_nm=list(map(str, (min(coords), max(coords)))),
                span_indices=[first, stop],
            )
        )
    return measured, windows


def compare_with_reference(evidence: dict) -> dict:
    """Check held-out inputs only after the independent course scan is complete."""
    case = evidence['case']
    model = _model(case)
    if (
        evidence['schema'] != 'topomt.benchlab.inferred-course-extent/1'
        or evidence['model_sha256'] != model.digest
        or evidence['protocol_sha256'] != PROTOCOL
    ):
        raise ValueError(
            'The scan does not belong to the reserved geometry and protocol'
        )
    spans, windows = _projections(evidence)
    result = dict(measured_runs=spans, windows=windows)
    if case == 'transition':
        _, bank, ((strip, floor),) = controls.fixture(case)
        reference = controls.certify_strip(model, strip, floor, bank)
        reference['vertices'] = [list(map(str, p)) for p in reference['vertices']]
        return dict(
            result,
            reference=reference,
            status='abstained'
            if not windows and reference['trial_shape'] == 'unresolved'
            else 'disagrees_with_transition',
        )

    ref = _read(REFERENCE_CASE / f'{case}_v1.json.gz', REFERENCES[case])
    if ref['model_sha256'] != model.digest or ref['state'] != evidence['state']:
        raise ArithmeticError('The held-out boxes have a different original capture')
    bounds = {}
    for axis, label in enumerate(('cleft', 'groove')):
        box = ref['cores'][label]
        a, b = F(box['lower_nm'][axis]), F(box['upper_nm'][axis])
        inner = a + (b - a) / 4, b - (b - a) / 4
        proposals = [w for w in windows if w['shape'] == f'{label}_candidate']
        hits = []
        for w in proposals:
            if w['axis'] != axis or not w['monotone']:
                continue
            lo, hi = map(F, w['bounds_nm'])
            hits.append(max(F(0), min(hi, inner[1]) - max(lo, inner[0])))
        bounds[label] = dict(
            qualified_runs=len(proposals),
            reference_middle_half_nm=list(map(str, inner)),
            max_middle_half_fraction=str(
                max(hits, default=F(0)) / (inner[1] - inner[0])
            ),
        )
    enough = len(windows) == 2 and all(
        row['qualified_runs'] == 1 and row['max_middle_half_fraction'] == '1'
        for row in bounds.values()
    )
    return dict(
        result,
        reference_sha256=REFERENCES[case],
        projection_checks=bounds,
        status='requires_volume_check' if enough else 'incomplete_window_support',
    )


def _run_paths(evidence, comparison):
    spans = evidence['spans']
    height = F(evidence['path_nm'][0][2])
    paths = {}
    for window in comparison['windows']:
        label = window['shape'].removesuffix('_candidate')
        first, stop = window['span_indices']
        rows = [spans[first]['start_nm'], *(r['stop_nm'] for r in spans[first:stop])]
        path = [point((F(p[0]), F(p[1]), height)) for p in rows]
        axis = window['axis']
        paths[label] = path if path[0][axis] < path[-1][axis] else list(reversed(path))
    return {label: paths[label] for label in ('cleft', 'groove')}


def _physical_station(path, axis, coordinate, probe):
    station = sections.station(path, axis, coordinate)
    course = review.Course(path)
    for i, (a, b) in enumerate(pairwise(path)):
        if a[axis] < b[axis] and a[axis] <= coordinate <= b[axis]:
            fraction = (coordinate - a[axis]) / (b[axis] - a[axis])
            distance = course.distances[i] + fraction * (
                course.distances[i + 1] - course.distances[i]
            )
            before, after = course._at(distance - probe), course._at(distance + probe)
            return station, point(sub(after, before))
    raise ArithmeticError('An inferred window has no transverse station')


def _box_record(low, high):
    return dict(
        lower_nm=list(map(str, low)),
        upper_nm=list(map(str, high)),
        volume_nm3=str((high[0] - low[0]) * (high[1] - low[1]) * (high[2] - low[2])),
    )


def _volume_controls(case, model, assignments, coarse, fine, refined):
    reference = _read(REFERENCE_CASE / f'{case}_v1.json.gz', REFERENCES[case])
    far_low = point((F(-31, 16), F(-15, 64), F(17, 64)))
    far_high = point((F(-15, 8), F(15, 64), F(1)))
    if _box_margin(model, Box(far_low, far_high)) <= 0:
        raise ArithmeticError('The independent narrow-end box is no longer clear')
    turn = point((0, 0 if case == 'right_angle' else 2 * fixed.H, trench.HEIGHT))
    if not point_is_free(model, turn):
        raise ArithmeticError('The independent elbow witness is blocked')

    layouts = {}
    for name, arr, supported in (
        ('coarse', coarse, assignments),
        ('refined', fine, refined),
    ):
        overlap = supported['cleft'] & supported['groove']
        exclusive = {k: ids - overlap for k, ids in supported.items()}
        remainder = set(arr.parts) - exclusive['cleft'] - exclusive['groove']
        sets = dict(
            cleft=exclusive['cleft'],
            groove=exclusive['groove'],
            overlap=overlap,
            unassigned=remainder,
            total=set(arr.parts),
        )
        check = {}
        for axis, label in enumerate(('cleft', 'groove')):
            core = reference['cores'][label]
            low, high = map(sections._from_record, (core['lower_nm'], core['upper_nm']))
            inner_low = sections._interpolate(low, high, F(1, 4))[axis]
            inner_high = sections._interpolate(low, high, F(3, 4))[axis]
            mid = _box_record(
                tuple(inner_low if i == axis else v for i, v in enumerate(low)),
                tuple(inner_high if i == axis else v for i, v in enumerate(high)),
            )
            check[label] = dict(
                core=sections._core(arr, core, exclusive[label]),
                middle_half=sections._core(arr, mid, exclusive[label]),
            )
        layouts[name] = dict(
            volumes_nm3={
                k: coverage._pair(sections._interval_sum(ids, arr.parts))
                for k, ids in sets.items()
            },
            core_checks=check,
            narrow_end_in_groove=sections._core(
                arr, _box_record(far_low, far_high), supported['groove']
            ),
            turn_unassigned=arr.part(turn, sections._signs(turn, arr.cuts))
            in remainder,
        )
    for key, interval in layouts['coarse']['volumes_nm3'].items():
        fixed._overlap(
            tuple(map(F, interval)),
            tuple(map(F, layouts['refined']['volumes_nm3'][key])),
        )
    passed = all(
        row['turn_unassigned']
        and row['narrow_end_in_groove']['fraction'] == '0'
        and all(
            v['middle_half']['fraction'] == '1' for v in row['core_checks'].values()
        )
        for row in layouts.values()
    )
    return dict(
        layouts=layouts, status='passed' if passed else 'failed_extent_controls'
    )


def measure_volume(evidence: dict, comparison: dict) -> dict:
    """Reassemble measured parts in two partitions before evaluating the held-out boxes."""
    if comparison['status'] != 'requires_volume_check':
        return dict(status='incomplete_window_support')
    case = evidence['case']
    model = _model(case)
    paths = _run_paths(evidence, comparison)
    topo, raw = trench._capture(model, 'python')
    if _state(topo, raw) != evidence['state']:
        raise ArithmeticError(
            'The strict capture changed between inference and measurement'
        )
    return _measure_on_capture(case, model, topo, paths)


def _measure_on_capture(case, model, topo, paths):
    """Keep the section selection and independent holdout fixed across captures."""
    cuts: list[tuple[Point, Point]] = []
    additional: list[tuple[Point, Point]] = []
    for axis, label in enumerate(('cleft', 'groove')):
        a, b = paths[label][0], paths[label][-1]
        n = sections.NORMALS[axis]
        cuts.extend(((a, n), (b, n)))
        f = (F(7, 8), F(1, 8))[axis]
        additional.append(
            (sections.station(paths[label], axis, a[axis] + f * (b[axis] - a[axis])), n)
        )
    registry = topo.to_records()
    coarse = sections.Arrangement(topo, cuts)
    assignments, fixed_samples = {}, {}
    for axis, (label, path) in enumerate(paths.items()):
        a, b = path[0][axis], path[-1][axis]
        positive, negative = (coarse.cuts.index((axis, x)) for x in (a, b))
        eligible = {
            i
            for i, row in coarse.parts.items()
            if row['sector'][positive] == 1 and row['sector'][negative] == -1
        }
        stations = [
            _physical_station(path, axis, a + f * (b - a), model.probe)
            for f in fixed.FRACTIONS
        ]
        rows = [
            fixed._section_parts(coarse, model, p, n, eligible) for p, n in stations
        ]
        fixed_samples[label] = rows
        assignments[label] = set.intersection(
            *(set(r['part_witnesses_nm']) for r in rows)
        )
    fine = sections.Arrangement(topo, cuts + additional, geometry=coarse.geometry)
    mapping = fixed._fine_owners(model, coarse, fine)
    refined = {
        k: {j for i in ids for j in mapping[i]} for k, ids in assignments.items()
    }
    checks = _volume_controls(case, model, assignments, coarse, fine, refined)
    if registry != topo.to_records():
        raise ArithmeticError('The inferred extent changed the original capture')
    return dict(
        checks,
        stations=fixed_samples,
        coarse_planes=coarse.records,
        refined_planes=fine.records,
        parents=mapping,
        assignments={k: sorted(ids) for k, ids in assignments.items()},
    )


def _readback(evidence):
    case = evidence['case']
    topo, raw = trench._capture(_model(case), 'python')
    if _state(topo, raw) != evidence['state']:
        raise ArithmeticError('Readback changed the captured wet or dry support')
    parent, opening = evidence['parent'], evidence['opening']
    volume = evidence['volume']
    cuts = [
        (puw.quantity(sections._from_record(p), 'nm'), row['normal'])
        for row in volume['coarse_planes']
        for p in row['stations_nm']
    ]
    query = topo.get_feature_joint_partition(parent, cuts, include_volumes=True)
    if (
        query['status'] not in ('bypass', 'separating')
        or query['planes'] != volume['coarse_planes']
    ):
        raise ArithmeticError('Readback changed the inferred boundary arrangement')
    assigned = {k: set(ids) for k, ids in volume['assignments'].items()}
    overlap = assigned['cleft'] & assigned['groove']
    exclusive = {k: ids - overlap for k, ids in assigned.items()}
    all_parts = set(query['parts'])
    groups = dict(
        exclusive,
        overlap=overlap,
        unassigned=all_parts - exclusive['cleft'] - exclusive['groove'],
        total=all_parts,
    )
    expected = volume['layouts']['coarse']['volumes_nm3']
    for name, ids in groups.items():
        fixed._overlap(
            sections._interval_sum(ids, query['parts']), tuple(map(F, expected[name]))
        )
    fixed._overlap(
        _bounds(topo.get_feature_center_volume(parent)['interval'], 'nm**3'),
        tuple(map(F, expected['total'])),
    )
    mouth = topo.get_feature_depth_profile(parent)['openings'][opening]['mouth_id']
    routes = {
        k: _route_record([list(map(str, p)) for p in route])
        for k, route in _run_paths(evidence, evidence['comparison']).items()
    }
    routes['course'] = _route_record(evidence['path_nm'])
    observations = []
    for row in evidence['comparison']['windows']:
        shape = row['shape']
        name = shape.removesuffix('_candidate')
        first, last = row['span_indices']
        spans = evidence['spans'][first:last]
        observations.append(
            dict(
                state='measured',
                shape=shape,
                attributed_volume_nm3=expected[name],
                depth_nm=_bounds_for(spans, 'depth_nm'),
                width_nm=_bounds_for(spans, 'width_nm'),
                location=dict(
                    kind='course_span', route=name, span_indices=[first, last]
                ),
            )
        )
    observations.append(
        dict(
            state='unresolved',
            shape=None,
            unassigned_parent_volume_nm3=expected['unassigned'],
            overlap_nm3=expected['overlap'],
            location=dict(kind='parent_remainder'),
        )
    )
    bundle = _bundle(
        topo,
        dict(parent=parent, mouth=mouth),
        opening,
        dict(
            summary='mixed',
            observations=observations,
            routes=routes,
            access=None,
            policy=dict(
                volume_nm3=expected,
                partition_key=query['partition_key'],
                attribution='exclusive_inferred_course_support',
                stability_scales=list(review.SCALES),
            ),
        ),
    )
    return _roundtrip(case, topo, parent, bundle)


def read_qualified_panel(panel: dict[str, dict]) -> dict:
    """Read the two observations on their captured parents after all control checks."""
    if (
        set(panel) != set(CASES)
        or any(
            row.get('case') != name
            or row.get('schema') != 'topomt.benchlab.inferred-course-extent/1'
            or row.get('protocol_sha256') != PROTOCOL
            or row.get('model_sha256') != _model(name).digest
            for name, row in panel.items()
        )
        or panel['transition'].get('comparison', {}).get('status') != 'abstained'
        or any(
            panel[name].get('volume', {}).get('status') != 'passed'
            for name in REFERENCES
        )
    ):
        raise ValueError(
            'The two bend volumes and the transition abstention must qualify'
        )
    return dict(
        schema='topomt.benchlab.inferred-course-readback/1',
        protocol_sha256=PROTOCOL,
        readback={name: _readback(panel[name]) for name in REFERENCES},
    )


def _read_json(path):
    with gzip.open(path, 'rt') as handle:
        return json.load(handle)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=(*CASES, 'readback'))
    parser.add_argument('output', type=Path)
    source = parser.add_mutually_exclusive_group()
    source.add_argument('--scan-only', action='store_true')
    source.add_argument('--saved-scan', type=Path)
    source.add_argument('--readback-panel', type=Path, metavar='DIRECTORY')
    parser.add_argument('--measure-volume', action='store_true')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    if args.case == 'readback':
        if args.readback_panel is None:
            parser.error('Readback requires the directory of three qualified receipts')
        panel = {
            case: _read_json(args.readback_panel / f'{case}_v1.json.gz')
            for case in CASES
        }
        _write(args.output, read_qualified_panel(panel))
        raise SystemExit(0)
    if args.readback_panel is not None:
        parser.error('Use readback to read the three qualified receipts')
    if args.saved_scan is None:
        data = scan(args.case)
    else:
        data = _read_json(args.saved_scan)
        if data['case'] != args.case or 'comparison' in data:
            parser.error('Expected a matching scan-only receipt')
    if not args.scan_only:
        data['comparison'] = compare_with_reference(data)
        if args.measure_volume and args.case != 'transition':
            data['volume'] = measure_volume(data, data['comparison'])
    _write(args.output, data)
