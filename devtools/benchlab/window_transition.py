"""Test serial area minima on bent arms with a common construction chamber."""

import argparse
import gzip
import json
from contextlib import nullcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

from devtools.benchlab import paired_apertures as paired
from devtools.benchlab import window_scales
from devtools.benchlab.elbow_evaluation import changed_balls_clear_box, paths_are_free
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.nonaxial_window_selection import (
    STEP,
    Interval,
    _interval,
    check_cuts,
)
from devtools.benchlab.ranked_window import select_by_area
from devtools.benchlab.relocated_window import _profile, _resize_ring
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.dfnd import region_graph

PROTOCOL = 'd833bb199b56c5e869a422e49b4ea183efe502d30b831efaf0ce4ce0461d21be'
PROTOCOL_PATH = paired.CASE / 'window_transition_protocol.md'
CALIBRATION = 'acaf4cef237b6571a7ee67c2ab29300c1a65a15ed15af7e627debbe24c5bbfa5'
CASES = ('contracting', 'reopening')


def _smaller(left: Interval, right: Interval) -> str:
    if left[1] < right[0]:
        return 'supported'
    return 'excluded' if left[0] >= right[1] else 'unresolved'


def _require(*conditions: str) -> str:
    if 'excluded' in conditions:
        return 'excluded'
    return 'unresolved' if 'unresolved' in conditions else 'supported'


def transition_rank(stations: list[dict]) -> dict:
    """Rank persistent stations at a contraction without using construction labels."""
    positions = [F(row['position_nm']) for row in stations]
    if any(b - a != STEP for a, b in pairwise(positions)):
        raise ValueError('Expected consecutive samples at the registered spacing')
    areas = [_interval(row['area_nm2']) for row in stations]
    if any(lo < 0 or lo > hi for lo, hi in areas):
        raise ValueError('Invalid section area interval')
    minima = [
        _require(
            _smaller(area, areas[i - 1]) if i else 'unresolved',
            _smaller(area, areas[i + 1]) if i + 1 < len(areas) else 'unresolved',
        )
        for i, area in enumerate(areas)
    ]
    return _rank_minima(stations, minima)


def _rank_minima(stations: list[dict], minima: list[str]) -> dict:
    """Compare ordered constrictions from either sampling or interval localization."""
    areas = [_interval(row['area_nm2']) for row in stations]
    # An uncertain minimum interrupts the sequence even when the volume
    # contrast excludes that station as a candidate chamber boundary.
    possible = [i for i, state in enumerate(minima) if state != 'excluded']
    rows = []
    for k, i in enumerate(possible):
        left = possible[k - 1] if k else None
        right = possible[k + 1] if k + 1 < len(possible) else None
        inward = (
            _smaller(areas[i], areas[left])
            if left is not None and minima[left] == 'supported'
            else 'unresolved'
        )
        outward = (
            _smaller(areas[right], areas[i])
            if right is not None and minima[right] == 'supported'
            else 'unresolved'
        )
        row = stations[i]
        rows.append(
            dict(
                position_nm=row['position_nm'],
                area_nm2=row['area_nm2'],
                minimum=minima[i],
                persistent=row['status'],
                inward=inward,
                outward=outward,
                status=_require(row['status'], minima[i], inward, outward),
            )
        )
    return dict(
        minima_nm=[row['position_nm'] for row in rows if row['minimum'] == 'supported'],
        comparisons=rows,
        **select_by_area(rows),
    )


def calibration() -> dict:
    """Apply the additional condition to the four archived station profiles."""
    payload = (paired.CASE / 'window_scales_predictions_v1.json.gz').read_bytes()
    if sha256(payload).hexdigest() != CALIBRATION:
        raise ValueError('Changed multiscale calibration archive')
    previous = json.loads(gzip.decompress(payload))
    return {
        name: transition_rank(profile['stations'])
        for group in ('calibration', 'cases')
        for name, profile in previous[group].items()
    }


def holdouts() -> tuple[dict[str, Model], dict[str, list[Point]]]:
    """Construct the matched bent arms with four altered distal atoms."""
    if sha256(PROTOCOL_PATH.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed contraction protocol')
    source, paths = paired._bent_lattice(9, PROTOCOL)
    source = _resize_ring(source, F(3, 4), F(13, 128))
    source = _resize_ring(source, F(1), F(3, 32))
    return {
        'contracting': _resize_ring(source, F(3, 2), F(9, 64)),
        'reopening': _resize_ring(source, F(3, 2), F(3, 32)),
    }, paths


def predict() -> dict:
    """Record both profile rankings before receiving the reference partitions."""
    previous = calibration()
    models, paths = holdouts()
    end = paths['turned'][1][0]
    cases = {}
    cache: dict = {}
    start = perf_counter()
    for name, model in models.items():
        profile = window_scales._rank(
            model, end, _profile(model, end, cache), cache, diagnose=set()
        )
        cases[name] = dict(profile, transition=transition_rank(profile['stations']))
    return dict(
        schema='topomt.benchlab.window-transition/1',
        protocol_sha256=PROTOCOL,
        calibration_sha256=CALIBRATION,
        calibration=previous,
        cases=cases,
        profile_seconds=perf_counter() - start,
    )


def reference_box() -> Box:
    """End the construction box at the first ordinary ring after the enlarged pair."""
    lo, hi = F(-1, 4), F(1, 4)
    return Box(point((lo, lo, lo)), point((F(5, 4), hi, hi)))


def evaluate(predictions: Path, case: str, backends: tuple[str, ...]) -> dict:
    """Check the two nested cuts independently of the frozen transition decision."""
    payload = predictions.read_bytes()
    frozen = json.loads(gzip.decompress(payload))
    models, paths = holdouts()
    source, profile = models[case], frozen['cases'][case]
    ranked = profile['transition']
    if (
        frozen['protocol_sha256'] != PROTOCOL
        or frozen['calibration_sha256'] != CALIBRATION
        or profile['source_sha256'] != source.digest
        or ranked != transition_rank(profile['stations'])
        or profile['area_rank'] != select_by_area(profile['stations'])
    ):
        raise ValueError('The frozen ranking does not match the study and fixture')
    start = perf_counter()
    box = reference_box()
    fixed = changed_balls_clear_box(models['contracting'], models['reopening'], box)
    core = paths['turned'][0]
    routes = paths_are_free(source, paths)
    chord = segment_is_free(source, core, paths['turned'][-1])
    if not fixed['certified'] or not all(routes.values()) or chord:
        raise ArithmeticError(
            'The reserved chamber or its bent paths failed verification'
        )
    window, rival = box.upper[0], F(1, 2)
    necks = {
        'east': point((window, 0, 0)),
        'west': point((box.lower[0], 0, 0)),
        'north': point((0, box.upper[1], 0)),
        'south': point((0, box.lower[1], 0)),
    }
    checks = check_cuts(source, box, paths, necks, {rival, window}, backends)
    interior, target = checks['candidates']
    if any('reference_volume_nm3' not in row for row in (interior, target)):
        raise ArithmeticError('Missing checked support for a declared cut')
    public = [
        paired._public_extents(source, backend, core, necks, checks)
        for backend in backends
    ]
    expected = str(window) if case == 'contracting' else None
    return dict(
        schema='topomt.benchlab.window-transition.check/1',
        case=case,
        prediction_sha256=sha256(payload).hexdigest(),
        backends=list(backends),
        routes_free=routes,
        chord_free=chord,
        same_box=fixed,
        public_chamber=public,
        meets_case_criterion=(
            ranked['selected_nm'] == expected
            and interior['part_openings'] == target['part_openings']
            and _interval(interior['missed_nm3'])[0] > 0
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
    if args.output.exists():
        parser.error('Use a new output path to preserve existing evidence')
    if args.verify is None:
        if args.case or args.rust_library:
            parser.error('--case and --rust-library require --verify')
        _write(args.output, predict())
    else:
        if args.case is None:
            parser.error('--verify requires --case')
        extension = _load_extension(args.rust_library) if args.rust_library else None
        selected = ('python', 'rust') if extension is not None else ('python',)
        with (
            patch.object(region_graph, '_load_installed_extension', lambda: extension)
            if extension is not None
            else nullcontext()
        ):
            _write(args.output, evaluate(args.verify, args.case, selected))
