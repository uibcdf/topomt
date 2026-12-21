"""Replay boundary alternatives on the Y, offset chamber, wide arm and wall passes."""

import argparse
from collections.abc import Sequence
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from time import perf_counter

from devtools.benchlab import surface_pass as surface
from devtools.benchlab import throat_volumes as tube
from devtools.benchlab import two_offset_windows as offset
from devtools.benchlab import wide_side_window as wide
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.boundary_alternatives import compare
from devtools.benchlab.catalog_topology import run
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.graph_arms_study import _source
from devtools.benchlab.junction_reference import LAB, Y, input_profile
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.regional_volumes import regional_volumes
from devtools.benchlab.section_partition_study import _capture, _frontiers
from devtools.benchlab.shape_study import locate
from devtools.benchlab.two_offset_window_evaluation import _landmarks
from devtools.benchlab.wide_side_window_study import REF_SHA as WIDE_REFERENCE
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.verify.geometry import point_is_free
from topomt.dfnd.identity import _digest

PROTOCOL = 'a0175e0970e1f0cd27f371022fc61fa87fc3ff7b3a873bab0b078a7080c15cbc'
OFFSET_REFERENCE = '7b46a788e91e63a4d1e38afb5809f1ee6553cc20c7786856b92e5316e277bcca'
INITIAL_Y_REFERENCE = '82948801482aa1d09c13e4ced63bb6392a1f0fa6e860daa16b0da060d5b457f9'


def _state(topo):
    data = topo.dfnd
    return dict(
        wet=_digest('wet', data.dfn.region_graph),
        dry=_digest(
            'dry',
            [
                c.raw_record
                for k, c in data.dfn.components.items()
                if k.startswith('DRY-')
            ],
        ),
    )


def _run(topo, parent, model, sections, anchors, certificate=None):
    before = _state(topo)
    features = topo.to_records()
    start = perf_counter()
    report = compare(
        topo, parent, model, sections, anchors, measure=True, certificate=certificate
    )
    if before != _state(topo) or features != topo.to_records():
        raise ArithmeticError('Boundary alternatives changed the baseline capture')
    print(
        f'{parent.feature_id}: {len(sections)} alternatives '
        f'in {perf_counter() - start:.3f} s including independent verification',
        flush=True,
    )
    return report | dict(capture=before)


def _owner(topo, features, p):
    hit = locate(topo.dfnd, p)
    (owner,) = [f for f in features if set(hit['region_ids']) & set(f.region_ids)]
    return owner


def _piece(row, candidate, name):
    result = row['candidates'][candidate]
    return result['pieces'][result['anchors'][name]]


def _y(backend, radius, certificate):
    topo = run(Y, radius, backend=backend)
    (parent,) = topo.get_features(by='type', value='channel')
    model = replace(input_profile(Y)[0], probe=F(topo.dfnd.dfn.query.probe_radius))
    junction = topo.get_feature_junction_candidates(parent.feature_id)
    expected = topo.dfnd.dfn.region_graph['components'][junction['component_id'] - 1]
    selections = {}
    frontiers = {}
    proposals = junction['inference']['thinned'].copy()
    # The first-band partition was verified before this comparison. It
    # provides a separate control once both thinning orders are scored.
    initial = None
    if radius == 2.4:
        (initial,) = _read(LAB / Y / 'joint_partition_v1.json.gz', INITIAL_Y_REFERENCE)[
            'results'
        ]['combinations']
        proposals['initial_band'] = junction['inference']['initial']
    for order, candidate in proposals.items():
        choices = list(_frontiers(topo.dfnd, expected, candidate))
        for bundle in product(*(rows for _, rows in choices)):
            key = f'{order}/' + '-'.join(str(i) for i, _, _ in bundle)
            selections[key] = [(p, n) for _, p, n in bundle]
            frontiers[key] = [
                dict(opening_id=oid, patch_id=item[0])
                for (oid, _), item in zip(choices, bundle, strict=True)
            ]
    if not selections:
        raise ArithmeticError('Expected graph frontier alternatives for the Y')
    report = _run(
        topo, parent, model, selections, {'center': point((0, 0, 0))}, certificate
    )
    if initial is not None:
        (name,) = [k for k in selections if k.startswith('initial_band/')]
        pieces = report['candidates'][name]['pieces']
        center = _piece(report, name, 'center')
        if sorted(len(row['opening_ids']) for row in pieces) != [0, 1, 1, 1]:
            raise ArithmeticError(
                'The frozen first band does not recover the three arms'
            )
        tube.common(
            tube._interval(center['volume']),
            tube._interval(initial['center_volume_nm3']),
        )
        report['initial_band_reference'] = INITIAL_Y_REFERENCE
    return report | dict(
        probe_A=radius,
        graph_candidates=junction['inference']['thinned'],
        selected_graph_patches=frontiers,
    )


def _offset(backend):
    controls = _read(offset.CASE / 'reference_v1.json.gz', OFFSET_REFERENCE)
    results = {}
    for r, key in ((0.09375, 'open'), (0.1328125, 'closed')):
        model = offset.model(r)
        box, tips, recentered, _ = _landmarks(model)
        _, _, original = landmarks('long_arm', model)
        topo, _, parents = _capture(model, backend)
        parent = _owner(topo, parents, tips['center'])
        cfg = dict()
        for k, table in [('axial', original), ('recentered', recentered)]:
            cfg[k] = [
                (p, ((1, 0, 0) if n in ('east', 'west') else (0, 1, 0)))
                for n, p in table.items()
                if n != 'center'
            ]
        report = _run(topo, parent, model, cfg, tips)
        frozen = next(row for row in controls['cuts'] if row['probe_nm'] == r)
        if frozen['hull']['model_sha256'] != model.digest:
            raise ValueError('Different frozen offset model')
        for name, options in cfg.items():
            failures = [
                i for i, (p, _) in enumerate(options) if not point_is_free(model, p)
            ]
            if report['candidates'][name].get('unavailable_sections', []) != failures:
                raise ArithmeticError('Different independent outlet station fit')
        if key == 'open':
            center = _piece(report, 'recentered', 'center')
            if center['opening_ids'] or len(center['boundary_portal_ids']) != 4:
                raise ArithmeticError(
                    'The recentered cut does not delimit the central box'
                )
            if (
                report['reference']['certificate_sha256']
                != frozen['hull']['topology_sha256']
            ):
                raise ValueError('Different verified full-hull reference')
            bounded, _ = regional_volumes(model, topo.dfnd.dfn.region_graph, box)
            report['checked_center_volume'] = tube._save(
                tube.common(
                    bounded,
                    tube._interval(center['volume']),
                    tube._interval(frozen['central']['volume_nm3']),
                )
            )
        else:
            if (
                report['anchor_original']['center']['opening_ids'] != []
                or not controls['sealed_central']
            ):
                raise ArithmeticError('The larger probe has no verified closed center')
            report['frozen_closed_volume'] = frozen['central']['volume_nm3']
        results[key] = report
    return results


def _wide(backend):
    frozen = _source(wide.CASE / 'reference_v1.json', WIDE_REFERENCE)
    result = {}
    for state in ('wide', 'plugged'):
        model, config = wide.fixture(state)
        topo, _, parents = _capture(model, backend)
        spacing = F(config['spacing_nm'])
        stations = {
            name: point([v * spacing for v in config['anchors'][name]])
            for name in ('west', 'east', 'distal')
        }
        parent = _owner(topo, parents, stations['distal'])
        n = (0, 1, 0)
        candidates = {
            'left': [(point((-F(1, 4), F(1, 4), 0)), n)],
            'middle': [(point((0, F(1, 4), 0)), n)],
            'higher': [(point((-F(1, 4), F(5, 16), 0)), n)],
        }
        report = _run(topo, parent, model, candidates, stations)
        if model.digest != frozen[state]['model_sha256']:
            raise ValueError('Different frozen side arm')
        for name, [(p, _)] in candidates.items():
            unavailable = report['candidates'][name]['status'] == 'unavailable'
            if unavailable == point_is_free(model, p):
                raise ArithmeticError('Different independent side station fit')
        if state == 'wide':
            if (
                report['reference']['certificate_sha256']
                != frozen[state]['topology_certificate_sha256']
            ):
                raise ValueError('Different verified wide-arm reference')
            for name in candidates:
                row = _piece(report, name, 'distal')
                if row['opening_ids']:
                    raise ArithmeticError(
                        'The selected distal support still reaches a mouth'
                    )
                y = candidates[name][0][0][1]
                lower = point((model.domain.lower[0], y, model.domain.lower[2]))
                bounded, _ = regional_volumes(
                    model, topo.dfnd.dfn.region_graph, Box(lower, model.domain.upper)
                )
                tube.common(bounded, tube._interval(row['volume']))
            report['checked_distal_candidates'] = sorted(candidates)
        else:
            if (
                report['anchor_original']['distal']['opening_ids'] != []
                or frozen[state]['connected']['distal_east']
            ):
                raise ArithmeticError(
                    'The plugged distal component should be physically enclosed'
                )
        result[state] = report
    return result


def _surface(backend):
    model, _ = surface.fixture()
    known = surface.read_reference()
    topo, _, parents = _capture(model, backend)
    north = known['routes']['north']
    anchors = {
        k: point(tuple(map(F, p)))
        for k, p in zip(
            ('left', 'right'),
            (north['points_nm'][0], north['points_nm'][-1]),
            strict=True,
        )
    }
    parent = _owner(topo, parents, anchors['left'])
    cuts = {
        name: [(point(tuple(map(F, row['crossing_nm']))), (1, 0, 0))]
        for name, row in known['routes'].items()
    }
    report = _run(topo, parent, model, cuts, anchors)
    if report['reference']['certificate_sha256'] != known['certificate_sha256']:
        raise ValueError('Different full-height wall reference')
    report['independent_cap_aperture_counts'] = known['cap_sections']
    return report


def main(argv: Sequence[str] | None = None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=('y235', 'y240', 'offset', 'wide', 'surface'))
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    parser.add_argument('--certificate', type=Path)
    args = parser.parse_args(argv)
    if (
        sha256((LAB / Y / 'boundary_alternatives_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Boundary alternative protocol changed')
    if args.case in ('y235', 'y240'):
        from json import loads

        proof = loads(args.certificate.read_bytes()) if args.certificate else None
        rows = _y(args.backend, float(args.case[1:]) / 100, proof)
    else:
        rows = {'offset': _offset, 'wide': _wide, 'surface': _surface}[args.case](
            args.backend
        )
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.boundary-alternatives/1',
            case=args.case,
            protocol_sha256=PROTOCOL,
            results=rows,
        ),
    )


if __name__ == '__main__':
    main()
