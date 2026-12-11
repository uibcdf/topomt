"""Challenge chamber selection with closer necks and shifted section samples."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.asymmetric_chamber import CASE as AREA_CASE
from devtools.benchlab.asymmetric_chamber import _choose_arm, _read
from devtools.benchlab.chamber_boundary_area import SECTIONS_SHA256, measure_arm
from devtools.benchlab.chamber_boundary_reference import (
    _covered_grid_plane,
    _native,
    _serial_landmarks,
)
from devtools.benchlab.chamber_boundary_sections import CASE as SERIAL_CASE
from devtools.benchlab.chamber_boundary_sections import (
    DIRECTIONS,
    profile,
    serial_model,
)
from devtools.benchlab.chamber_boundary_sections import INPUT as SERIAL_INPUT
from devtools.benchlab.elbow_evaluation import _four_distinct
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.offset_window_evaluation import _center_mouths
from devtools.benchlab.whole_region_limit import _case_limit
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest

CASE = SERIAL_CASE.parent / 'chamber_with_adjacent_necks'
INPUT = '0db4f7eab8f2cc7c3874240b03c7c8e83d4fa48669f2365ca506168fc64fd264'
PROTOCOL = 'e93276b15fb140d4d732cf3024186d098be192383e2f9ff2819b780a4f235700'
SERIAL_REFERENCE = '9b0384d5c8d8f9f7cedc187924ed865d10145e5e1e7a88844aae508aa9fa14c8'
AREA_PREDICTIONS = '2e3851b34e1f641d946c8892309e837ff0bf71b2d847fd1175ab5396457bfbf8'


def config() -> dict:
    """Check the registered geometry, parent and sampling protocol."""
    raw = (CASE / 'input_v1.json').read_bytes()
    cfg = json.loads(raw)
    if sha256(raw).hexdigest() != INPUT or cfg['parent_input_sha256'] != SERIAL_INPUT:
        raise ValueError('The adjacent-neck input differs from its registration')
    if sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The sampling protocol changed')
    return cfg


def adjacent_model() -> Model:
    """Exchange the cardinal wall radii at the second and third east planes."""
    cfg = config()
    parent = serial_model()
    if parent.probe != Fraction(cfg['probe_nm']):
        raise ValueError('The probe must match the parent study')
    h = Fraction(cfg['spacing_nm'])
    old, new = (
        h * cfg[k]
        for k in ('old_distal_east_plane_lattice', 'new_distal_east_plane_lattice')
    )
    radii = {a.center: a.radius for a in parent.atoms}
    swapped = {}
    for y, z in ((-h, 0), (h, 0), (0, -h), (0, h)):
        a, b = point((old, y, z)), point((new, y, z))
        if radii[a] <= radii[b]:
            raise ValueError('The original distal neck must have larger cardinal atoms')
        swapped[a], swapped[b] = radii[b], radii[a]
    return replace(
        parent,
        source_sha256=INPUT,
        atoms=tuple(
            replace(a, radius=swapped[a.center]) if a.center in swapped else a
            for a in parent.atoms
        ),
    )


def _tied_minima(bounds: list[tuple[Fraction, Fraction]]) -> list[tuple[int, int]]:
    """Find overlapping pairs separated below both flank samples by strict bounds."""
    pairs = []
    for i in range(1, len(bounds) - 2):
        lo, hi = bounds[i]
        right_lo, right_hi = bounds[i + 1]
        if max(lo, right_lo) <= min(hi, right_hi) and max(hi, right_hi) < min(
            bounds[i - 1][0], bounds[i + 2][0]
        ):
            pairs.append((i, i + 1))
    return pairs


def _observe(source: Model, h: Fraction, phase: Fraction) -> tuple[dict, dict]:
    radius = profile(source, h, phase=phase)
    selected = {}
    for name, r in radius.items():
        stations = [Fraction(row['distance_nm']) for row in r['samples']]
        readout = _choose_arm(r, measure_arm(source, name, stations, h))
        if r['status'] == 'measured':
            bounds = [
                (Fraction(s['radius_nm'][0]), Fraction(s['radius_nm'][1]))
                for s in r['samples']
            ]
            readout['overlapping_minima_pairs_nm'] = [
                [str(stations[a]), str(stations[b])] for a, b in _tied_minima(bounds)
            ]
        selected[name] = readout
    return radius, selected


def predict() -> dict:
    """Apply the unchanged area rule on each registered station grid."""
    cfg = config()
    h = Fraction(cfg['spacing_nm'])
    saved = _read(SERIAL_CASE / 'sections_v1.json.gz', SECTIONS_SHA256)['cases'][
        'serial_necks'
    ]
    cases = {}
    for name, source in (('serial', serial_model()), ('adjacent', adjacent_model())):
        phases = {}
        for label in cfg['station_phases_in_steps']:
            radial, selected = _observe(source, h, Fraction(label))
            if (
                name == 'serial'
                and label == '0'
                and (radial != saved['arms'] or source.digest != saved['model_sha256'])
            ):
                raise ValueError(
                    'The aligned serial-neck radius scan must replay exactly'
                )
            phases[label] = selected
        cases[name] = dict(model_sha256=source.digest, phases=phases)
    return dict(
        schema='topomt.benchlab.adjacent-necks.predictions/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        spacing_nm=str(h / 8),
        cases=cases,
    )


def _certify_critical_radii(
    source: Model, h: Fraction, planes: dict[str, Fraction]
) -> dict:
    radii = {a.center: a.radius for a in source.atoms}
    result = {}
    for name, x in planes.items():
        probe = h - radii[point((x, h, 0))]
        center = point((x, 0, 0))
        margins = [
            _squared(center, a.center) - (a.radius + probe) ** 2 for a in source.atoms
        ]
        # The axial center is free below contact. The enclosing tiles prove
        # that no point in the plane is free at or above that radius.
        if min(margins) != 0 or not _covered_grid_plane(
            replace(source, probe=probe), x, h
        ):
            raise ArithmeticError(
                'The registered neck threshold lacks a geometric certificate'
            )
        result[name] = str(probe)
    return result


def _reference(source: Model, box: Box, tips: dict, windows: dict, h: Fraction) -> dict:
    cfg = config()
    planes = {
        'proximal': h * cfg['proximal_east_plane_lattice'],
        'distal': h * cfg['new_distal_east_plane_lattice'],
    }
    between = replace(source, probe=Fraction(cfg['intermediate_probe_nm']))
    approach = segment_is_free(between, tips['center'], windows['east'])
    covered = _covered_grid_plane(between, planes['distal'], h)
    paths = {k: segment_is_free(source, tips['center'], tips[k]) for k in DIRECTIONS}
    budget = VolumeRequest(absolute_nm3=Fraction(1, 10**9))
    central = _measure(replace(source, domain=box), windows, budget)
    hull = _measure(source, tips, budget)
    native = _native(source, tips)
    qualified = (
        all(paths.values())
        and approach
        and covered
        and _four_distinct(central)
        and _center_mouths(hull)
    )
    matched = native['center_reaches_all_mouths'] and sorted(
        native['openings']
    ) == sorted(map(len, hull['incidence'].values()))
    region_limit = None
    if qualified and matched:
        prediction = dict(
            cuts=[dict(result_key=native['result_key'])],
            open_component_id=native['component_id'],
        )
        region_limit = _case_limit(
            source,
            prediction,
            dict(hull=hull, central=central),
            {},
            methods=(),
            bound_crossing=True,
        )
    return dict(
        qualified_geometry=qualified,
        native_agrees=matched,
        central=central,
        hull=hull,
        dfnd=native,
        center_to_mouth_paths=paths,
        intermediate_probe_nm=str(between.probe),
        proximal_reachable=approach,
        distal_plane_covered=covered,
        critical_radii_nm=_certify_critical_radii(source, h, planes),
        whole_region_limit=region_limit,
    )


def _score(arms: dict, windows: dict, half_step: Fraction) -> dict:
    scores = {}
    for name, (axis, _) in DIRECTIONS.items():
        target = abs(windows[name][axis])
        selected = {}
        for method, key in (('radius', 'first_radius_nm'), ('area', 'selected_nm')):
            location = arms[name][key]
            if location is None:
                selected[method] = dict(status='unresolved', error_nm=None)
            else:
                error = Fraction(location) - target
                status = (
                    'within_sampling_tolerance'
                    if abs(error) <= half_step
                    else 'misplaced'
                )
                selected[method] = dict(status=status, error_nm=str(error))
        scores[name] = dict(expected_nm=str(target), **selected)
    return scores


def _first_area_ratio(arm: dict) -> tuple[Fraction, Fraction]:
    areas = {
        s['distance_nm']: list(map(Fraction, s['area_nm2'])) for s in arm['samples']
    }
    first, second = arm['minima'][:2]
    lo, hi = areas[first]
    next_lo, next_hi = areas[second]
    return lo / next_hi, hi / next_lo


def _compare_thresholds(cases: dict, scores: dict) -> dict:
    """Test whether one ratio threshold could explain both east boundaries."""
    moved = _read(AREA_CASE / 'predictions_v1.json.gz', AREA_PREDICTIONS)['cases'][
        'moved_neck'
    ]['arms']['east']
    previous = _read(SERIAL_CASE / 'reference_v1.json.gz', SERIAL_REFERENCE)[
        'comparison'
    ]['moved_neck']['east']
    adjacent = cases['adjacent']['phases']['0']['east']
    if (
        moved['minima'][1] != previous['reference_nm']
        or adjacent['minima'][0] != scores['adjacent']['0']['east']['expected_nm']
    ):
        raise ValueError(
            'The ratio comparison requires the independently located first and second windows'
        )
    moved_ratio = _first_area_ratio(moved)
    adjacent_ratio = _first_area_ratio(adjacent)
    return dict(
        moved_neck_area_predictions_sha256=AREA_PREDICTIONS,
        moved_first_over_second=list(map(str, moved_ratio)),
        adjacent_first_over_second=list(map(str, adjacent_ratio)),
        no_fixed_threshold=moved_ratio[1] < adjacent_ratio[0],
    )


def evaluate(predictions_path: Path) -> dict:
    """Verify the fixed geometry and score both rules on all station grids."""
    raw = predictions_path.read_bytes()
    predicted = json.loads(gzip.decompress(raw))
    if (predicted['input_sha256'], predicted['protocol_sha256']) != (INPUT, PROTOCOL):
        raise ValueError('The predictions use a different geometry or sampling rule')
    h = Fraction(config()['spacing_nm'])
    source = adjacent_model()
    box, tips, windows = _serial_landmarks(source)
    previous = _read(SERIAL_CASE / 'reference_v1.json.gz', SERIAL_REFERENCE)
    cases = predicted['cases']
    if (
        source.digest != cases['adjacent']['model_sha256']
        or previous['held_out']['hull']['model_sha256']
        != cases['serial']['model_sha256']
    ):
        raise ValueError(
            'The comparison requires the original and adjacent-neck models'
        )
    scores = {
        name: {
            phase: _score(arms, windows, h / 16)
            for phase, arms in case['phases'].items()
        }
        for name, case in cases.items()
    }
    return dict(
        schema='topomt.benchlab.adjacent-necks.reference/1',
        predictions_sha256=sha256(raw).hexdigest(),
        serial_reference_sha256=SERIAL_REFERENCE,
        half_step_nm=str(h / 16),
        scores=scores,
        paired_threshold_diagnostic=_compare_thresholds(cases, scores),
        held_out=_reference(source, box, tips, windows, h),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    stage = parser.add_mutually_exclusive_group()
    stage.add_argument('--reference', type=Path)
    stage.add_argument('--model', action='store_true')
    args = parser.parse_args()
    if args.model:
        args.output.write_text(
            json.dumps(adjacent_model().to_record(), indent=1, sort_keys=True) + '\n'
        )
    else:
        _write(args.output, evaluate(args.reference) if args.reference else predict())
