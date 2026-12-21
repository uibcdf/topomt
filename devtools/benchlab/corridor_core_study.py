"""Replay geometric junction localization against fixed independent landmarks."""

import argparse
import json
from collections.abc import Sequence
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from time import perf_counter

from devtools.benchlab import unequal_junction as fork
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.atomic_junction_reference import lattice_model, vacant_sites
from devtools.benchlab.boundary_alternatives import compare
from devtools.benchlab.boundary_alternatives_study import _state
from devtools.benchlab.catalog_topology import run
from devtools.benchlab.corridor_core import localize, proposed_boundaries
from devtools.benchlab.corridor_path import _pair
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.junction_reference import LAB, Y, input_profile
from devtools.benchlab.section_partition_study import _capture, _checker
from devtools.benchlab.terminal_incidence import assess_fan
from devtools.benchlab.terminal_incidence_study import Y_REPLAYS, _fork_model
from devtools.reference_validator.model import Box, decode_point, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import _squared, contains

PROTOCOL = 'a7a1b91e3251be5465d951a6c1f59ad1aa5c6695fbc2921a35763adc970da680'
CASES = ('y235', 'y240', 'unequal', 'narrow', 'bend', 'dogleg')


def _point(row):
    return point(list(map(F, row)))


def _dogleg():
    _, spec, _ = fork.fixture(fork.CASES[0])
    west = ((1, -1, 0), (-1, -1, 0), (-1, -1, -1), (-3, -1, -1))
    paths = list(zip(west, west[1:]))
    paths.extend((spec['origin'], spec['tips'][k]) for k in ('north', 'upper'))
    config = spec | dict(tips=spec['tips'] | dict(west=west[-1]))
    holes = vacant_sites(paths)
    model = lattice_model(config, holes, record_digest([fork.INPUT, PROTOCOL, west]))
    return model, config, holes


def _test_frame(case, backend):
    if case.startswith('y'):
        radius = int(case[1:]) / 100
        topo = run(Y, radius, backend=backend)
        model = replace(input_profile(Y)[0], probe=F(topo.dfnd.dfn.query.probe_radius))
        return topo, model, None
    if case == 'dogleg':
        model, design, holes = _dogleg()
        return _capture(model, backend)[0], model, (design, holes, None)
    model, design, holes, expected = _fork_model(case)
    return _capture(model, backend)[0], model, (design, holes, expected)


def _reference(case, model, proof, source):
    if case.startswith('y'):
        prior = input_profile(Y)[1]
        origin = decode_point(prior['anchors']['junction']['point'])
        assessment = dict(
            source_pdb_sha256=model.source_sha256,
            reference_point_nm=list(map(str, origin)),
            distance_limit_nm='1/4',
        )
        return origin, None, assessment
    design, holes, expected = source
    name = fork.CASES[int(case == 'bend')]
    checked = fork.reference(name, model, proof, design, holes)
    if expected is not None and (
        checked['model'] != expected['model']
        or checked['certificate'] != expected['certificate']
    ):
        raise ValueError('Changed independent lattice reference')
    return _point(checked['center_nm']), Box(*map(_point, checked['box_nm'])), checked


def _audit_fits(solver, mouths, prediction, origin, box):
    fit_points = {
        n: _point(f['center_nm'])
        for n, f in prediction['fits'].items()
        if f['status'] == 'localized'
    }
    if not fit_points:
        return fit_points, {}
    hull = {
        str(i): _point(approach['seed_nm'])
        for i, approach in prediction['approaches'].items()
    }
    actual = solver.checker.query_anchors(anchors=hull | fit_points, pairs=[])[
        'locations'
    ]
    if any(
        actual[str(i)]['boundary_patch_id'] != mouths_inverse
        for i, mouths_inverse in mouths.items()
    ):
        raise ArithmeticError(
            'An approaching route starts outside its independently identified opening'
        )
    regions = {actual[name]['region_id'] for name in hull}
    if len(regions) != 1 or None in regions:
        raise ArithmeticError('Approaches start in different components')
    (region,) = regions
    result = {}
    for label, p in fit_points.items():
        loc = actual[label]
        if loc['region_id'] != region or loc['boundary_patch_id'] is not None:
            raise ArithmeticError('The proposed core has a different independent owner')
        deviation = _squared(p, origin)
        result[label] = dict(
            independent_region=region,
            position_error_nm=_pair(_sqrt(deviation, 128)),
            meets_location_budget=contains(box, p)
            if box is not None
            else deviation <= F(1, 16),
            criterion='reference_voxel' if box is not None else 'distance_from_origin',
        )
    return fit_points, result


def _cuts(topo, feature, model, certificate, prediction, fits, origin):
    sections = {}
    omitted = []
    for label in fits:
        for q in (1, 2):
            key = f'{label}/{q}r'
            row = proposed_boundaries(model.probe, prediction['fits'][label], q)
            if row is None:
                omitted.append(key)
            else:
                sections[key] = row
    if not sections:
        return dict(unavailable=omitted, candidates={})
    anchors = {**fits, 'construction': origin}
    report = compare(
        topo, feature, model, sections, anchors, certificate=certificate, measure=False
    )
    gate = assess_fan(report)
    summaries = {}
    for label, candidate in gate['candidates'].items():
        selected = report['candidates'][label]
        measured = []
        for core in candidate.get('centers', []):
            (zone,) = [
                i
                for i, p in enumerate(selected['pieces'])
                if core['parts'] == p['part_ids']
            ]
            measured.append(
                dict(
                    parts=core['parts'],
                    contains_fit=selected['anchors'][label.split('/')[0]] == zone,
                    contains_construction=selected['anchors']['construction'] == zone,
                )
            )
        summaries[label] = measured
    return dict(
        report=report,
        gate=gate,
        anchors_in_admitted_centers=summaries,
        unavailable=omitted,
    )


def _previous_y(case, topo, feature, model, fits, origin):
    label = case[1:]
    digest = Y_REPLAYS[label]
    saved = _read(LAB / Y / f'boundary_alternatives_{label}_v1.json.gz', digest)[
        'results'
    ]
    stations = {
        k: [(_point(s['position_nm']), tuple(map(F, s['normal']))) for s in rows]
        for k, rows in saved['sections'].items()
    }
    observed = compare(
        topo,
        feature,
        model,
        stations,
        dict(fits, center=origin),
        measure=False,
        check_reference=False,
    )
    for name, row in observed['candidates'].items():
        prior = saved['candidates'][name]
        if (
            prior['blocked_portals'] != row['blocked_portals']
            or prior['anchors']['center'] != row['anchors']['center']
            or [
                {k: v for k, v in part.items() if k != 'volume'}
                for part in prior['pieces']
            ]
            != row['pieces']
        ):
            raise ArithmeticError('The previous Y partition has changed')
    gate = assess_fan(observed)
    placements = {}
    for name, admitted in gate['candidates'].items():
        candidate = observed['candidates'][name]
        rows = []
        for core in admitted.get('centers', []):
            (piece,) = [
                i
                for i, p in enumerate(candidate['pieces'])
                if p['part_ids'] == core['parts']
            ]
            rows.append(
                dict(
                    parts=core['parts'],
                    contains_reference=candidate['anchors']['center'] == piece,
                    contained_fits=[
                        label for label in fits if candidate['anchors'][label] == piece
                    ],
                )
            )
        if rows:
            placements[name] = rows
    return dict(prior_sha256=digest, assignments=placements)


def study(case, backend, certificate=None):
    start = perf_counter()
    topo, model, source = _test_frame(case, backend)
    (feature,) = topo.get_features(by='type', value='channel')
    before = _state(topo)
    inventory = topo.to_records()
    proof = certificate if certificate is not None else topology_certificate(model)
    solver, openings = _checker(model, topo.dfnd, proof)
    start_prediction = perf_counter()
    prediction = localize(model, topo.dfnd, feature, solver)
    frozen = record_digest(prediction)
    print(
        f'{case} {prediction["status"]} in {perf_counter() - start_prediction:.3f} s',
        flush=True,
    )
    if prediction['status'] == 'unresolved_approach':
        print(
            {
                k: (v['status'], v.get('depth_r'))
                for k, v in prediction['approaches'].items()
            },
            flush=True,
        )
    result = dict(
        prediction=prediction,
        prediction_sha256=frozen,
        capture=before,
        certificate_sha256=record_digest(proof),
        geometry=dict(length_unit='nm', area_unit='nm**2'),
    )
    origin, box, proof_notes = _reference(case, model, proof, source)
    result['independent'] = proof_notes
    if len(openings) != len(prediction['opening_ids']):
        raise ArithmeticError('Independent mouth inventory changed')
    if prediction['status'] != 'requires_three_openings':
        fits, localization = _audit_fits(
            solver, {v: k for k, v in openings.items()}, prediction, origin, box
        )
        result['localization'] = localization
        if fits:
            result['proposed_cuts'] = _cuts(
                topo, feature, model, proof, prediction, fits, origin
            )
            if case.startswith('y'):
                result['frozen_cuts'] = _previous_y(
                    case, topo, feature, model, fits, origin
                )
    if _state(topo) != before or topo.to_records() != inventory:
        raise ArithmeticError('Corridor experiment changed the captured analysis')
    print(f'{case} total {perf_counter() - start:.3f} s', flush=True)
    return result


def main(argv: Sequence[str] | None = None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    parser.add_argument('--certificate', type=Path)
    args = parser.parse_args(argv)
    if (
        sha256((LAB / Y / 'corridor_core_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Corridor core protocol changed')
    proof = json.loads(args.certificate.read_bytes()) if args.certificate else None
    row = study(args.case, args.backend, proof)
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.corridor-core/1',
            case=args.case,
            protocol_sha256=PROTOCOL,
            results=row,
        ),
    )


if __name__ == '__main__':
    main()
