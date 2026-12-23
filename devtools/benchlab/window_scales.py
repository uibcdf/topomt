"""Measure how long an inward connected-volume contrast persists along an arm."""

import argparse
import gzip
import json
from contextlib import nullcontext
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

from devtools.benchlab import paired_apertures as paired
from devtools.benchlab import window_sides
from devtools.benchlab.elbow_evaluation import changed_balls_clear_box, paths_are_free
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.nonaxial_window_selection import Interval, _interval, check_cuts
from devtools.benchlab.ranked_window import select_by_area
from devtools.benchlab.relocated_window import _profile, _resize_ring
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.dfnd import region_graph

PROTOCOL = '7f597ce762f77f0176e2a97d48881ab0afa8d752b468338818423a8beed97392'
PROTOCOL_PATH = paired.CASE / 'window_scales_protocol.md'
CALIBRATION = 'df09ddb078003c124ebfbc7a5b4e24ea76ac79c7aff79ca246f4e3d737a086f2'
CASES = ('single_window', 'repeated_window')
WINDOW = F(1)
COMPETITORS = {'single_window': F(5, 4), 'repeated_window': F(2)}


def contrast_status(contrast: Interval, *, same_model: bool) -> str:
    """Separate exact local symmetry from zero contained in uncertain bounds."""
    if same_model or contrast[1] <= 0:
        return 'nonpositive'
    return 'positive' if contrast[0] > 0 else 'unresolved'


def persistent_status(base: str, required_scales: tuple[str, str]) -> str:
    """Require positive contrast at both longer lengths with supported shoulders."""
    if base == 'excluded' or 'nonpositive' in required_scales:
        return 'excluded'
    return (
        'supported'
        if base == 'supported' and required_scales == ('positive', 'positive')
        else 'unresolved'
    )


def holdouts() -> tuple[dict[str, Model], dict[str, list[Point]]]:
    """Build the reserved arms, with or without a repeated remote pattern."""
    if sha256(PROTOCOL_PATH.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed multiscale window protocol')
    source, paths = paired._bent_lattice(11, PROTOCOL)
    source = _resize_ring(source, F(3, 4), F(3, 32))
    source = _resize_ring(source, F(5, 4), F(19, 128))
    repeated = _resize_ring(source, F(7, 4), F(3, 32))
    repeated = _resize_ring(repeated, F(9, 4), F(19, 128))
    return {'single_window': source, 'repeated_window': repeated}, paths


def _strict_area_minimum(row: dict) -> bool:
    upper = _interval(row['area_nm2'])[1]
    return all(
        upper < _interval(area)[0]
        for left, right in row['shoulder_areas_nm2']
        for area in (left, right)
    )


def _contrast(
    source: Model, station: F, length: F, end: F, minima: list[F], cache: dict
) -> dict:
    if station < length or station + length > end:
        return dict(length_nm=str(length), status='censored')
    anchor = point((station, 0, 0))
    inward, outward = [
        window_sides.side(source, 0, direction, length, anchor, cache)
        for direction in (-1, 1)
    ]
    a, b = _interval(inward['volume_nm3']), _interval(outward['volume_nm3'])
    bounds = a[0] - b[1], a[1] - b[0]
    same_model = inward['model_sha256'] == outward['model_sha256']
    return dict(
        length_nm=str(length),
        status=contrast_status(bounds, same_model=same_model),
        inward_minus_outward_nm3=list(map(str, bounds)),
        same_model=same_model,
        other_minima_nm=[str(x) for x in minima if 0 < abs(x - station) <= length],
        local_model_sha256=[side['model_sha256'] for side in (inward, outward)],
        volume_certificates=[
            side['volume_certificate_sha256'] for side in (inward, outward)
        ],
    )


def _rank(
    source: Model, end: F, profile: dict, cache: dict, *, diagnose: set[F]
) -> dict:
    """Extend a frozen baseline profile only at compatible or diagnostic stations."""
    if profile['source_sha256'] != source.digest:
        raise ValueError('The base profile used another atomic model')
    minima = [
        F(row['position_nm'])
        for row in profile['stations']
        if _strict_area_minimum(row)
    ]
    rows = []
    for candidate in profile['stations']:
        x = F(candidate['position_nm'])
        base = candidate['status']
        row = dict(
            position_nm=str(x),
            area_nm2=candidate['area_nm2'],
            base_status=base,
            status=base,
        )
        if base != 'excluded' or x in diagnose:
            short, middle, long = [
                _contrast(source, x, length, end, minima, cache)
                for length in (source.probe, 2 * source.probe, 4 * source.probe)
            ]
            row.update(
                scales=[short, middle, long],
                status=persistent_status(base, (middle['status'], long['status'])),
            )
        rows.append(row)
    return dict(
        source_sha256=source.digest, stations=rows, area_rank=select_by_area(rows)
    )


def predict() -> dict:
    """Freeze the calibration readback and both independent predictions."""
    archive = (paired.CASE / 'paired_apertures_predictions_v1.json.gz').read_bytes()
    if sha256(archive).hexdigest() != CALIBRATION:
        raise ValueError('Changed paired-aperture calibration archive')
    previous = json.loads(gzip.decompress(archive))['cases']
    calibrated, old_paths = paired.geometry()
    models, paths = holdouts()
    start = perf_counter()
    cache: dict = {}
    old_end, end = (flow['turned'][1][0] for flow in (old_paths, paths))
    calibration = {
        name: _rank(
            model,
            old_end,
            previous[name],
            cache,
            diagnose={paired.NEAR, paired.REMOTE, F(1), F(2)},
        )
        for name, model in calibrated.items()
    }
    cases = {
        name: _rank(model, end, _profile(model, end, cache), cache, diagnose=set())
        for name, model in models.items()
    }
    return dict(
        schema='topomt.benchlab.window-scales/1',
        protocol_sha256=PROTOCOL,
        calibration_sha256=CALIBRATION,
        calibration=calibration,
        cases=cases,
        profile_seconds=perf_counter() - start,
    )


def evaluate(predictions: Path, case: str, backends: tuple[str, ...]) -> dict:
    """Check two declared cuts independently after receiving the frozen ranking."""
    payload = predictions.read_bytes()
    frozen = json.loads(gzip.decompress(payload))
    if (
        frozen['protocol_sha256'] != PROTOCOL
        or frozen['calibration_sha256'] != CALIBRATION
    ):
        raise ValueError('The frozen ranking used a different study protocol')
    models, paths = holdouts()
    source, profile = models[case], frozen['cases'][case]
    ranking = profile['area_rank']
    if profile['source_sha256'] != source.digest or ranking != select_by_area(
        profile['stations']
    ):
        raise ValueError('The frozen ranking used a different input or rule')
    start = perf_counter()
    core = paths['turned'][0]
    routes = paths_are_free(source, paths)
    chord_free = segment_is_free(source, core, paths['turned'][-1])
    if not all(routes.values()) or chord_free:
        raise ArithmeticError(
            'The reserved bent arm fails the independent route checks'
        )
    lo, hi = F(-1, 4), F(1, 4)
    box = Box(point((lo, lo, lo)), point((WINDOW, hi, hi)))
    fixed = changed_balls_clear_box(
        models['single_window'], models['repeated_window'], box
    )
    if not fixed['certified']:
        raise ArithmeticError('The remote aperture pattern can reach the near box')
    necks = {
        'east': point((WINDOW, 0, 0)),
        'west': point((lo, 0, 0)),
        'north': point((0, hi, 0)),
        'south': point((0, lo, 0)),
    }
    competitor = COMPETITORS[case]
    # Both frozen predictions retained an additional interior cut of equal area.
    # Measure it separately to quantify the ambiguity without revising the rule.
    interior = F(1, 2)
    checks = check_cuts(
        source, box, paths, necks, {interior, WINDOW, competitor}, backends
    )
    checked = {F(row['east_plane_nm']): row for row in checks['candidates']}
    first, second = checked[WINDOW], checked[competitor]
    if case == 'single_window':
        selection_ok = ranking['selected_nm'] == str(WINDOW)
    else:
        rows = {row['position_nm']: row for row in profile['stations']}
        selection_ok = ranking['status'] == 'ambiguous' and all(
            rows[str(x)]['status'] == 'supported' for x in (WINDOW, competitor)
        )
    return dict(
        schema='topomt.benchlab.window-scales.check/1',
        case=case,
        prediction_sha256=sha256(payload).hexdigest(),
        backends=list(backends),
        routes_free=routes,
        chord_free=chord_free,
        same_near_box=fixed,
        ranked=ranking,
        supplemental_cuts_nm=[str(interior)],
        meets_case_criterion=(
            selection_ok
            and 'excess_nm3' in second
            and _interval(second['excess_nm3'])[0] > 0
            and first['part_openings'] == second['part_openings']
        ),
        verification_seconds=perf_counter() - start,
        **checks,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--verify', type=Path)
    parser.add_argument('--case', choices=CASES)
    parser.add_argument('--rust-library', type=Path)
    args = parser.parse_args()
    if args.verify is None:
        _write(args.output, predict())
    else:
        if args.case is None:
            parser.error('--verify requires --case')
        extension = _load_extension(args.rust_library) if args.rust_library else None
        backends = ('python', 'rust') if extension is not None else ('python',)
        with (
            patch.object(region_graph, '_load_installed_extension', lambda: extension)
            if extension is not None
            else nullcontext()
        ):
            _write(args.output, evaluate(args.verify, args.case, backends))
