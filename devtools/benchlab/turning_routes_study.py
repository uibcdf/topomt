"""Replay the finite turning-route localization and its spatial boundaries."""

import argparse
import json
from collections.abc import Sequence
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from time import perf_counter

from devtools.benchlab import unequal_junction as fork
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.atomic_junction_reference import lattice_model, vacant_sites
from devtools.benchlab.boundary_alternatives import compare
from devtools.benchlab.boundary_alternatives_study import _state
from devtools.benchlab.corridor_core_study import (
    _dogleg,
    _point,
    _reference,
    _test_frame,
)
from devtools.benchlab.corridor_path import _pair
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.section_partition_study import _capture, _checker
from devtools.benchlab.terminal_incidence import assess_fan
from devtools.benchlab.throat_volumes import _interval, _save
from devtools.benchlab.turning_routes import localize_turns, station
from devtools.reference_validator.model import record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    segment_is_free,
)
from devtools.reference_validator.verify.polytope import _dot

PROTOCOL = '3a4ef9b4bf34c079df3b9e37c0fc36b1f007815ea6f19142b57ce183d4653ed4'
CASES = ('dogleg', 'dogleg_larger', 'north_dogleg', 'y235', 'bend')
OFFSETS = {'near': F(3, 32), 'far': F(9, 32)}


def _atomic_fixture(case):
    if case == 'dogleg_larger':
        base, design, holes = _dogleg()
        return replace(base, probe=F(7, 64)), design, holes
    _, spec, _ = fork.fixture(fork.CASES[0])
    north = ((1, -1, 0), (1, 0, 0), (2, 0, 0), (2, 2, 0))
    paths = list(pairwise(north))
    paths.extend((spec['origin'], spec['tips'][k]) for k in ('west', 'upper'))
    config = spec | dict(tips=spec['tips'] | dict(north=north[-1]))
    holes = vacant_sites(paths)
    model = lattice_model(config, holes, record_digest([fork.INPUT, PROTOCOL, north]))
    return model, config, holes


def _frame(case, backend):
    if case not in ('dogleg_larger', 'north_dogleg'):
        return _test_frame(case, backend)
    model, design, holes = _atomic_fixture(case)
    return _capture(model, backend)[0], model, (design, holes, None)


def _large_turns(path):
    vectors = [
        tuple(y - x for x, y in zip(a, b, strict=True)) for a, b in pairwise(path)
    ]
    return sum(
        _dot(a, b) <= 0 or 4 * _dot(a, b) ** 2 <= 3 * _dot(a, a) * _dot(b, b)
        for a, b in pairwise(vectors)
    )


def _check_centers(model, solver, openings, prediction, origin, box):
    centers = {
        f'{scale}-{index}': row
        for scale, v in prediction['scales'].items()
        for index, row in enumerate(v['centers'], 1)
    }
    if not centers:
        return {}, {}
    seed_queries = {
        f'mouth-{oid}': _point(p) for oid, p in prediction['seeds_nm'].items()
    }
    core_queries = {n: _point(r['center_nm']) for n, r in centers.items()}
    checked = solver.checker.query_anchors(
        anchors=seed_queries | core_queries, pairs=[]
    )['locations']
    mouths = {i: source for source, i in openings.items()}
    if any(
        checked[f'mouth-{i}']['boundary_patch_id'] != patch
        for i, patch in mouths.items()
    ):
        raise ArithmeticError(
            'An endpoint does not match its independently identified mouth'
        )
    coverage = {checked[n]['region_id'] for n in seed_queries | core_queries}
    if len(coverage) != 1 or None in coverage:
        raise ArithmeticError(
            'The route geometry has inconsistent independent ownership'
        )
    if any(checked[n]['boundary_patch_id'] is not None for n in core_queries):
        raise ArithmeticError('A proposed junction lies on an original opening')
    scores = {}
    for name, center in centers.items():
        p = core_queries[name]
        d2 = _squared(p, origin)
        turns, blocked = {}, []
        for oid, route in center['routes'].items():
            path = [_point(q) for q in route['points_nm']]
            turns[oid] = _large_turns(path)
            if not segment_is_free(model, path[0], path[-1]):
                blocked.append(oid)
        scores[name] = dict(
            error_nm=_pair(_sqrt(d2, 128)),
            meets_location_budget=contains(box, p)
            if box is not None
            else d2 <= F(1, 16),
            route_turns_at_least_30_degrees=turns,
            obstructed_endpoint_chords=blocked,
        )
    return centers, scores


def _section_sets(centers):
    proposals, rejected = {}, []
    for n, candidate in centers.items():
        routes = [
            [_point(p) for p in reversed(row['points_nm'])]
            for row in candidate['routes'].values()
        ]
        for scale, offset in OFFSETS.items():
            key = f'{n}/{scale}'
            positions = [station(path, offset) for path in routes]
            if any(p is None for p in positions):
                rejected.append(key)
            else:
                proposals[key] = positions
    return proposals, rejected


def _fixed_selections(previous):
    partitions = previous.get('partitions', {})
    verified = partitions.get('gate', {}).get('candidates', {})
    return {
        f'fixed/{n}': [
            (_point(s['position_nm']), tuple(map(F, s['normal']))) for s in rows
        ]
        for n, rows in partitions.get('report', {}).get('sections', {}).items()
        if verified[n]['status'] in ('admitted', 'multiple_centers')
    }


def _compare_cuts(topo, parent, model, certificate, centers, origin, previous):
    proposals, missing = _section_sets(centers)
    carried = _fixed_selections(previous) if previous is not None else {}
    if not proposals and not carried:
        return dict(unavailable=missing)
    observers = {'construction': origin} | {
        n: _point(r['center_nm']) for n, r in centers.items()
    }
    report = compare(
        topo,
        parent,
        model,
        proposals | carried,
        observers,
        measure=True,
        certificate=certificate,
    )
    gate = assess_fan(report)
    labels = {}
    for name, row in gate['candidates'].items():
        candidate = report['candidates'][name]
        measured = []
        for center in row.get('centers', []):
            (i,) = [
                i
                for i, p in enumerate(candidate['pieces'])
                if center['parts'] == p['part_ids']
            ]
            observed = candidate['anchors']
            measured.append(
                dict(
                    parts=center['parts'],
                    contains_reference=observed['construction'] == i,
                    contained_predictions=[k for k in centers if observed[k] == i],
                    volume=candidate['pieces'][i]['volume'],
                )
            )
        labels[name] = measured
    outcomes = dict(
        report=report,
        gate=gate,
        admitted_center_checks=labels,
        unavailable=missing,
        fresh_gate=assess_fan(report, list(proposals)),
    )
    if carried:
        outcomes['fixed_gate'] = assess_fan(report, list(carried))
    return outcomes


def _fixed_volume_changes(previous, current):
    def reference_volumes(labels):
        return [r['volume'] for r in labels if r['contains_reference']]

    bounds = {}
    before = previous['partitions']['admitted_center_checks']
    now = current['admitted_center_checks']
    for name in current['fixed_gate']['candidates']:
        entry = name.removeprefix('fixed/')
        original = reference_volumes(before[entry])
        revised = reference_volumes(now[name])
        if len(original) == len(revised) == 1:
            bounds[entry] = dict(
                nominal_volume=original[0],
                larger_probe_volume=revised[0],
                decrease=_save(_interval(original[0]) - _interval(revised[0])),
            )
    return bounds


def study(case, backend, certificate=None, fixed=None):
    start = perf_counter()
    topo, model, source = _frame(case, backend)
    (parent,) = topo.get_features(by='type', value='channel')
    before = _state(topo)
    features = topo.to_records()
    prediction = localize_turns(model, topo.dfnd, parent)
    frozen = record_digest(prediction)
    print(
        f'{case} {prediction["status"]}: roadmap {perf_counter() - start:.3f} s',
        flush=True,
    )
    out = dict(
        prediction=prediction,
        prediction_sha256=frozen,
        capture=before,
        geometry=dict(length_unit='nm', volume_unit='nm**3'),
    )
    proof = certificate if certificate is not None else topology_certificate(model)
    solver, openings = _checker(model, topo.dfnd, proof)
    point_nm, box, reference = _reference(case, model, proof, source)
    if len(openings) != len(prediction['opening_ids']):
        raise ArithmeticError('Independent physical terminal count differs')
    out['independent'] = reference
    out['certificate_sha256'] = solver.checker.result['certificate_sha256']
    centers, scores = _check_centers(model, solver, openings, prediction, point_nm, box)
    out['localization'] = scores
    if (centers or fixed is not None) and not case.startswith('y'):
        partitions = _compare_cuts(topo, parent, model, proof, centers, point_nm, fixed)
        out['partitions'] = partitions
        if fixed is not None and 'fixed_gate' in partitions:
            out['fixed_section_volume_change_nm3'] = _fixed_volume_changes(
                fixed, partitions
            )
    if before != _state(topo) or features != topo.to_records():
        raise ArithmeticError('The turning route study changed the captured analysis')
    print(f'{case} total {perf_counter() - start:.3f} s', flush=True)
    return out


def main(argv: Sequence[str] | None = None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    parser.add_argument('--certificate', type=Path)
    parser.add_argument('--fixed', type=Path)
    args = parser.parse_args(argv)
    if (
        sha256((fork.CASE / 'turning_routes_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Turning route protocol changed')
    prior = None
    if args.case == 'dogleg_larger':
        if args.fixed is None:
            parser.error('The larger probe requires the nominal dogleg replay')
        raw = args.fixed.read_bytes()
        record = _read(args.fixed, sha256(raw).hexdigest())
        if (
            record['case'] != 'dogleg'
            or record['protocol_sha256'] != PROTOCOL
            or record['results']['prediction']['model_sha256'] != _dogleg()[0].digest
        ):
            raise ValueError(
                'Expected the nominal dogleg replay on the identical atomic model'
            )
        prior = record['results']
    elif args.fixed is not None:
        parser.error('Use a fixed-plane replay only for the larger dogleg probe')
    proof = json.loads(args.certificate.read_bytes()) if args.certificate else None
    result = study(args.case, args.backend, proof, prior)
    if args.fixed is not None:
        result['fixed_source_sha256'] = sha256(args.fixed.read_bytes()).hexdigest()
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.turning-routes/1',
            case=args.case,
            protocol_sha256=PROTOCOL,
            results=result,
        ),
    )


if __name__ == '__main__':
    main()
