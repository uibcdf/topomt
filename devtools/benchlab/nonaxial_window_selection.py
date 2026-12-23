"""Test a two-scale window criterion on a bent arm with a competing neck."""

import argparse
import gzip
import json
from contextlib import nullcontext
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

from devtools.benchlab import nonaxial_chamber_admission as admission
from devtools.benchlab import window_sides
from devtools.benchlab.chamber_boundary_area import area_bounds
from devtools.benchlab.chamber_boundary_sections import _rectangle
from devtools.benchlab.elbow_evaluation import (
    changed_balls_clear_box,
    landmarks,
    paths_are_free,
)
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.nonaxial_window_profile import _minimum
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.window_shape import PROBE
from devtools.reference_validator.model import Box, Model, point, record_digest
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.dfnd import region_graph

PROTOCOL = '4f12285d4830a3fb7475f54d56c7acb6aaaef13792bca13b6b5147fdae879e14'
PROTOCOL_PATH = admission.elbow.CASE / 'nonaxial_window_selection_protocol.md'
DISTAL = F(1, 2)
STEP = F(1, 16)
Interval = tuple[F, F]


def _interval(values: list[str]) -> Interval:
    low, high = map(F, values)
    return low, high


def evidence(
    section: Interval,
    inward_section: Interval,
    outward_section: Interval,
    inward_volume: Interval,
    outward_volume: Interval,
) -> str:
    """Require a bounded local minimum and strictly more volume inward."""
    inequalities = (
        (section, inward_section),
        (section, outward_section),
        (outward_volume, inward_volume),
    )
    if any(left[0] >= right[1] for left, right in inequalities):
        return 'excluded'
    if all(left[1] < right[0] for left, right in inequalities):
        return 'supported'
    return 'unresolved'


def select(stations: dict[F, list[str]]) -> dict:
    """Keep every compatible station unless one alone is fully supported."""
    possible = [x for x, results in stations.items() if 'excluded' not in results]
    supported = [x for x in possible if set(stations[x]) == {'supported'}]
    if not possible:
        status = 'no_supported_boundary'
    elif len(possible) > 1:
        status = 'ambiguous'
    elif not supported:
        status = 'unresolved'
    else:
        status = 'selected'
    return dict(
        status=status,
        possible_nm=list(map(str, possible)),
        selected_nm=str(supported[0]) if status == 'selected' else None,
    )


def held_out_model() -> tuple[Model, Model]:
    """Tighten a distal ring without altering any aperture of the reference box."""
    base = admission.elbow.model('far_elbow', float(PROBE))
    sites = {
        point((DISTAL, F(y, 4), F(z, 4))) for y, z in ((-1, 0), (1, 0), (0, -1), (0, 1))
    }
    selected = {atom.center for atom in base.atoms if atom.radius == F(1, 8)}
    if not sites.issubset(selected):
        raise ValueError('The registered distal ring requires four original wall atoms')
    source = replace(
        base,
        atoms=tuple(
            replace(atom, radius=F(19, 128)) if atom.center in sites else atom
            for atom in base.atoms
        ),
        source_sha256=record_digest(dict(parent=base.digest, protocol=PROTOCOL)),
    )
    return base, source


def profile(source: Model, start: F, end: F, cache: dict) -> dict:
    """Measure the supplied axial leg using stations defined without window labels."""
    lengths = (source.probe / 2, source.probe)
    areas: dict[F, Interval] = {}
    statuses: dict[F, list[str]] = {}
    rows = []

    def area(x: F) -> Interval:
        if x not in areas:
            areas[x] = area_bounds(source, _rectangle(0, x, F(1, 8), F(1, 8)))
        return areas[x]

    for step in range(1, int((end - start) / STEP) + 1):
        x = start + step * STEP
        if x - lengths[-1] < start or x + lengths[-1] > end:
            continue
        observations = []
        section = area(x)
        for length in lengths:
            anchor = point((x, 0, 0))
            inward, outward = [
                window_sides.side(source, 0, direction, length, anchor, cache)
                for direction in (-1, 1)
            ]
            inside = _interval(inward['volume_nm3'])
            outside = _interval(outward['volume_nm3'])
            left, right = area(x - length), area(x + length)
            decision = evidence(section, left, right, inside, outside)
            observations.append(
                dict(
                    length_nm=str(length),
                    flank_areas_nm2=[list(map(str, left)), list(map(str, right))],
                    inward_volume_nm3=inward['volume_nm3'],
                    outward_volume_nm3=outward['volume_nm3'],
                    volume_certificates=[
                        side['volume_certificate_sha256'] for side in (inward, outward)
                    ],
                    sleeve_model_sha256=[
                        side['model_sha256'] for side in (inward, outward)
                    ],
                    status=decision,
                )
            )
        rows.append(
            dict(
                position_nm=str(x),
                area_nm2=list(map(str, section)),
                scales=observations,
            )
        )
        statuses[x] = [entry['status'] for entry in observations]
    return dict(
        source_sha256=source.digest,
        stations=rows,
        minimum_area_nm=_minimum(rows, 'area_nm2') if rows else [],
        **select(statuses),
    )


def predict() -> dict:
    """Freeze the calibration, holdout and negative observations without scoring."""
    if sha256(PROTOCOL_PATH.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed window selection protocol')
    cache: dict = {}
    calibration = admission.elbow.model('near_elbow', float(PROBE))
    _, near_paths, _ = landmarks('near_elbow')
    _, held_out = held_out_model()
    _, far_paths, _ = landmarks('far_elbow')
    tube = window_sides.tube()
    if not isinstance(tube.domain, Box):
        raise ValueError('The negative control requires an axial box')
    start = perf_counter()
    results = {
        'near_elbow': profile(calibration, F(0), near_paths['turned'][1][0], cache),
        'distal_neck': profile(held_out, F(0), far_paths['turned'][1][0], cache),
        'uniform_tube': profile(
            tube, tube.domain.lower[0], tube.domain.upper[0], cache
        ),
    }
    return dict(
        schema='topomt.benchlab.nonaxial-window-selection/1',
        protocol_sha256=PROTOCOL,
        cases=results,
        profile_seconds=perf_counter() - start,
    )


def _positive_difference(a: Interval, b: Interval) -> list[str]:
    return list(map(str, (max(F(0), a[0] - b[1]), max(F(0), a[1] - b[0]))))


def check_cuts(
    source: Model,
    box: Box,
    paths: dict,
    necks: dict,
    positions: set[F],
    backends: tuple[str, ...],
) -> dict:
    """Verify nested east cuts and score their volumes against the reference box."""
    core, bend = paths['turned'][:2]
    fractions = tuple(sorted((x - core[0]) / (bend[0] - core[0]) for x in positions))
    topo, capture, rows = admission._predictions(
        source, paths, necks, backends[0], fractions=fractions
    )
    for backend in backends[1:]:
        _, other_capture, other_rows = admission._predictions(
            source, paths, necks, backend, fractions=fractions
        )
        if capture != other_capture or [
            admission.joint._pack(row[2]) for row in rows
        ] != [admission.joint._pack(row[2]) for row in other_rows]:
            raise ArithmeticError('Native chamber partitions differ across backends')
    result = admission._evaluate(source, box, topo, rows, core)
    checked = result['candidates']
    target = necks['east'][0]
    (reference,) = [row for row in checked if F(row['east_plane_nm']) == target]
    if 'reference_volume_nm3' not in reference:
        raise ArithmeticError('The registered chamber cut lacks verified support')
    target_volume = _interval(reference['reference_volume_nm3'])
    for row in checked:
        x = F(row['east_plane_nm'])
        if 'reference_volume_nm3' not in row:
            continue
        volume = _interval(row['reference_volume_nm3'])
        row.update(
            missed_nm3=_positive_difference(target_volume, volume)
            if x < target
            else ['0', '0'],
            excess_nm3=_positive_difference(volume, target_volume)
            if x > target
            else ['0', '0'],
        )
    return dict(original_mouths=capture['mouths'], **result)


def _diameter_contrast(source: Model, stations: list[str], cache: dict) -> list[dict]:
    """Describe a larger post hoc neighborhood around the compatible stations."""
    length = 2 * source.probe
    rows = []
    for station in stations:
        anchor = point((F(station), 0, 0))
        inward, outward = [
            window_sides.side(source, 0, direction, length, anchor, cache)
            for direction in (-1, 1)
        ]
        a, b = _interval(inward['volume_nm3']), _interval(outward['volume_nm3'])
        rows.append(
            dict(
                position_nm=station,
                inward_minus_outward_nm3=list(map(str, (a[0] - b[1], a[1] - b[0]))),
                sleeve_model_sha256=[
                    side['model_sha256'] for side in (inward, outward)
                ],
                volume_certificates=[
                    side['volume_certificate_sha256'] for side in (inward, outward)
                ],
            )
        )
    return rows


def evaluate(predictions: Path, backends: tuple[str, ...]) -> dict:
    """Score the frozen decisions and independently check the held-out extents."""
    payload = predictions.read_bytes()
    saved = json.loads(gzip.decompress(payload))
    if (
        saved['protocol_sha256'] != PROTOCOL
        or sha256(PROTOCOL_PATH.read_bytes()).hexdigest() != PROTOCOL
    ):
        raise ValueError('The frozen prediction used a different protocol')
    base, source = held_out_model()
    cases = saved['cases']
    guess = cases['distal_neck']
    if guess['source_sha256'] != source.digest:
        raise ValueError('The frozen prediction used a different held-out geometry')
    box, paths, necks = landmarks('far_elbow')
    core = paths['turned'][0]
    path_checks = paths_are_free(source, paths)
    chord_free = segment_is_free(source, core, paths['turned'][-1])
    unchanged = changed_balls_clear_box(base, source, box)
    if not all(path_checks.values()) or chord_free or not unchanged['certified']:
        raise ArithmeticError(
            'The held-out geometry fails its independent construction checks'
        )
    target = necks['east'][0]
    positions = {target, DISTAL}
    if guess['selected_nm'] is not None:
        positions.add(F(guess['selected_nm']))
    start = perf_counter()
    result = check_cuts(source, box, paths, necks, positions, backends)
    _, _, calibration_necks = landmarks('near_elbow')
    calibration = cases['near_elbow']['selected_nm']
    held_out = guess['selected_nm']
    cache: dict = {}
    models = dict(
        near_elbow=admission.elbow.model('near_elbow', float(PROBE)),
        distal_neck=source,
        uniform_tube=window_sides.tube(),
    )
    if any(
        model.digest != cases[name]['source_sha256'] for name, model in models.items()
    ):
        raise ValueError('The frozen prediction used a different control geometry')
    diagnostic = {
        name: _diameter_contrast(model, cases[name]['possible_nm'], cache)
        for name, model in models.items()
    }
    return dict(
        schema='topomt.benchlab.nonaxial-window-selection.check/1',
        prediction_sha256=sha256(payload).hexdigest(),
        model_sha256=source.digest,
        backends=list(backends),
        paths_free=path_checks,
        chord_free=chord_free,
        same_reference_box=unchanged,
        reference_window_nm=str(target),
        matches_reference=held_out == str(target) if held_out is not None else None,
        calibration_matches=(
            calibration == str(calibration_necks['east'][0])
            if calibration is not None
            else None
        ),
        negative_abstains=cases['uniform_tube']['selected_nm'] is None,
        diameter_diagnostic_nm=str(2 * source.probe),
        diameter_diagnostic=diagnostic,
        verification_seconds=perf_counter() - start,
        **result,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--verify', type=Path, help='Score a frozen prediction archive')
    parser.add_argument(
        '--rust-library', type=Path, help='Isolated Rust clipper for the verification'
    )
    args = parser.parse_args()
    if args.verify is None:
        _write(args.output, predict())
    else:
        extension = _load_extension(args.rust_library) if args.rust_library else None
        with (
            patch.object(region_graph, '_load_installed_extension', lambda: extension)
            if extension is not None
            else nullcontext()
        ):
            backends = ('python', 'rust') if extension is not None else ('python',)
            _write(args.output, evaluate(args.verify, backends))
