"""Evaluate interval-valued sections against a bounded terminal arm reference."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.adjacent_chamber_necks import adjacent_model
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_arm_width import _relation
from devtools.benchlab.chamber_boundary_area import area_bounds_over_slab
from devtools.benchlab.chamber_boundary_reference import _native, _serial_landmarks
from devtools.benchlab.chamber_boundary_sections import (
    DIRECTIONS,
    profile,
    serial_model,
)
from devtools.benchlab.chamber_minimum_reference import _neck_certificate
from devtools.benchlab.chamber_minimum_refinement import CASE as SHIFTED_CASE
from devtools.benchlab.chamber_minimum_refinement import (
    Interval,
    _measure_grid,
    shifted_model,
)
from devtools.benchlab.elbow_evaluation import _four_distinct
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.neck_control_predictions import INPUT as PARENT_INPUT
from devtools.benchlab.neck_control_predictions import model as control_model
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.offset_window_evaluation import _center_mouths
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest

SHORT = SHIFTED_CASE.parent / 'chamber_with_short_arm'
TAPER = SHIFTED_CASE.parent / 'chamber_with_tapered_arm'
INPUTS = {
    'short': '6a46b5150fbfa25dd1bf03ae971d1d2e853b5d3233bc28bf1f56d86cb7834f6c',
    'taper': '546bbe1ee5d21266857f9cf14f6f95425b6c97ca43f185523ba65930c94344f5',
}
PROTOCOL = '88148d667a43013b4af85651c803f46faab035058c8d55f4d86fbfaa1ec78c73'
REFINED = 'ae7c5e589e2b6c12b15c27b31aeaaf648ec4a6d647f00852e05ec7472e4aca86'
H = Fraction(1, 4)
PHASES = ('0', '1/4', '1/2')
TOLERANCE = Fraction(1, 10)


def reserved_model(name: str) -> Model:
    """Receive one reserved edit of the long-arm, four-window chamber."""
    cases = {'short': SHORT, 'taper': TAPER}
    raw = (cases[name] / 'input_v1.json').read_bytes()
    cfg = json.loads(raw)
    if (
        sha256(raw).hexdigest() != INPUTS[name]
        or cfg['parent_input_sha256'] != PARENT_INPUT
    ):
        raise ValueError('The reserved geometry or its parent changed')
    source = control_model('long_arm', float(Fraction(cfg['probe_nm'])))
    if Fraction(cfg['spacing_nm']) != H or not isinstance(source.domain, Box):
        raise ValueError('The reserved edits require the registered box and lattice')
    if name == 'short':
        final_layer = H * cfg['last_retained_east_layer_lattice']
        position = Fraction(cfg['east_mouth_nm'])
        atoms = tuple(
            replace(a, center=point((position, *a.center[1:])))
            if a.center[0] == final_layer
            else a
            for a in source.atoms
            if a.center[0] <= final_layer
        )
        domain = Box(source.domain.lower, point((position, *source.domain.upper[1:])))
        return replace(source, atoms=atoms, domain=domain, source_sha256=INPUTS[name])
    radii = {
        point((H * int(layer), H * y, H * z)): Fraction(radius)
        for layer, radius in cfg['east_cardinal_radii_nm'].items()
        for y, z in ((-1, 0), (1, 0), (0, -1), (0, 1))
    }
    if not radii.keys() <= {a.center for a in source.atoms}:
        raise ValueError('A tapered aperture is missing an atom')
    return replace(
        source,
        source_sha256=INPUTS[name],
        atoms=tuple(
            replace(a, radius=radii[a.center]) if a.center in radii else a
            for a in source.atoms
        ),
    )


def _models() -> dict[str, Model]:
    return dict(
        moved=control_model('moved_neck', 0.09375),
        serial=serial_model(),
        adjacent=adjacent_model(),
        shifted=shifted_model(H),
        short=reserved_model('short'),
        taper=reserved_model('taper'),
    )


def _verify_protocol() -> None:
    if sha256((SHORT / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The arm-reference protocol changed')


def locate() -> dict:
    """Receive the saved controls and refine new candidates without reference planes."""
    _verify_protocol()
    prior = _read(SHIFTED_CASE / 'refinement_v1.json.gz', REFINED)['cases']
    cases = {}
    for name, source in _models().items():
        if name in prior:
            frozen = prior[name]
            if frozen['model_sha256'] != source.digest:
                raise ValueError('The refinement reused a different control')
            phases = {phase: frozen['phases'][phase]['east'] for phase in PHASES}
        else:
            phases = {}
            for phase in PHASES:
                samples = profile(source, H, phase=Fraction(phase))['east']
                phases[phase] = _measure_grid(source, H, {'east': samples})['east']
        cases[name] = dict(model_sha256=source.digest, phases=phases)
    return dict(
        schema='topomt.benchlab.chamber-arm-reference.locations/1',
        protocol_sha256=PROTOCOL,
        source_refinement_sha256=REFINED,
        inputs_sha256=INPUTS,
        cases=cases,
    )


def _interval_area(source: Model, slabs: list[Interval]) -> Interval:
    bounds = [area_bounds_over_slab(source, 0, s, H / 2) for s in slabs]
    return min(lo for lo, _ in bounds), max(hi for _, hi in bounds)


def _segment_relation(first: Interval, second: Interval, all_mean: Interval) -> str:
    delta_lower, delta_upper = second[0] - first[1], second[1] - first[0]
    tolerance_lo, tolerance_hi = (TOLERANCE * v for v in all_mean)
    if delta_upper < -tolerance_hi:
        return 'narrowing'
    if delta_lower > tolerance_hi:
        return 'widening'
    if -tolerance_lo <= delta_lower and delta_upper <= tolerance_lo:
        return 'stable'
    return 'unresolved'


def _terminal(source: Model, start: Fraction, end: Fraction) -> dict:
    center = (start + end) / 2
    half = H / 2
    budget = VolumeRequest(absolute_nm3=Fraction(1, 10**9))
    halves = [
        Box(point((a, -half, -half)), point((b, half, half)))
        for a, b in ((start, center), (center, end))
    ]
    receipts = [_measure(replace(source, domain=box), {}, budget) for box in halves]
    lengths = (end - start) / 2
    means = [
        (Fraction(r['volume_nm3'][0]) / lengths, Fraction(r['volume_nm3'][1]) / lengths)
        for r in receipts
    ]
    first, second = means
    overall = (first[0] + second[0]) / 2, (first[1] + second[1]) / 2
    return dict(
        bounds_nm=[str(start), str(end)],
        length_nm=str(end - start),
        shortened=end - start < H,
        mean_nm2=list(map(str, overall)),
        half_means_nm2=[list(map(str, m)) for m in means],
        stability=_segment_relation(first, second, overall),
        volumes=receipts,
    )


def _decide(relations: list[str]) -> dict:
    for i, relation in enumerate(relations):
        if relation == 'at_most_arm_width':
            return dict(status='selected', index=i)
        if relation == 'overlapping_bounds':
            return dict(status='overlapping_area', index=None)
    return dict(status='no_width_match', index=None)


def _phase(source: Model, entry: dict, terminal_cache: dict[str, dict]) -> dict:
    if not isinstance(source.domain, Box):
        raise ValueError('The terminal sleeve needs a box hull')
    candidates = entry['minima']
    if not candidates:
        return dict(status='no_constriction', terminal_key=None)
    end = source.domain.upper[0]
    last = max(Fraction(b) for m in candidates for _, b in m['enclosures_nm'])
    start = max(end - H, last)
    if start >= end:
        return dict(status='no_terminal_length', terminal_key=None)
    key = str(start)
    if key not in terminal_cache:
        terminal_cache[key] = _terminal(source, start, end)
    terminal = terminal_cache[key]
    mean = Fraction(terminal['mean_nm2'][0]), Fraction(terminal['mean_nm2'][1])
    rows = []
    for m in candidates:
        slabs = [(Fraction(a), Fraction(b)) for a, b in m['enclosures_nm']]
        area = _interval_area(source, slabs)
        rows.append(
            dict(
                enclosures_nm=m['enclosures_nm'],
                area_nm2=list(map(str, area)),
                relation=_relation(area, mean),
            )
        )
    naive = _decide([m['relation'] for m in rows])
    stable_decision = (
        naive
        if terminal['stability'] == 'stable'
        else dict(status='unstable_arm_reference', index=None)
    )
    return dict(
        status='measured',
        sections=rows,
        terminal_key=key,
        without_stability=naive,
        with_stability=stable_decision,
    )


def _receive_locations(locations_path: Path) -> tuple[dict, str]:
    raw = locations_path.read_bytes()
    archive = json.loads(gzip.decompress(raw))
    if (
        archive['protocol_sha256'],
        archive['source_refinement_sha256'],
        archive['inputs_sha256'],
    ) != (PROTOCOL, REFINED, INPUTS):
        raise ValueError('The locations use a different study protocol')
    return archive, sha256(raw).hexdigest()


def measure(locations_path: Path, *, selected_case: str | None = None) -> dict:
    """Measure arm stability and interval areas before reading target locations."""
    _verify_protocol()
    archive, digest = _receive_locations(locations_path)
    rows = {}
    for name, source in _models().items():
        if selected_case is not None and name != selected_case:
            continue
        entry = archive['cases'][name]
        if entry['model_sha256'] != source.digest:
            raise ValueError('The location result uses a different model')
        terminal: dict[str, dict] = {}
        phases = {
            phase: _phase(source, x, terminal) for phase, x in entry['phases'].items()
        }
        rows[name] = dict(model_sha256=source.digest, terminal=terminal, phases=phases)
    return dict(
        schema='topomt.benchlab.chamber-arm-reference.measurements/1',
        protocol_sha256=PROTOCOL,
        locations_sha256=digest,
        cases=rows,
    )


def _geometry(
    source: Model,
    *,
    window_span: Fraction | None = None,
    east_window_nm: Fraction | None = None,
) -> dict:
    box, tips, windows = _serial_landmarks(source)
    if east_window_nm is not None:
        box = Box(box.lower, point((east_window_nm, *box.upper[1:])))
        windows['east'] = point((east_window_nm, 0, 0))
    chamber = _measure(replace(source, domain=box), windows)
    hull = _measure(source, tips)
    paths = {n: segment_is_free(source, tips['center'], tips[n]) for n in DIRECTIONS}
    native = _native(source, tips)
    return dict(
        chamber=chamber,
        hull=hull,
        dfnd=native,
        open_paths=paths,
        east_window=_neck_certificate(
            source, 0, windows['east'][0], H, axial_half_width=window_span
        ),
        qualified_geometry=all(paths.values())
        and _four_distinct(chamber)
        and _center_mouths(hull),
        native_agrees=native['center_reaches_all_mouths']
        and sorted(native['openings']) == sorted(map(len, hull['incidence'].values())),
    )


def evaluate(measurements_path: Path) -> dict:
    """Evaluate known proximal windows and check the two new geometries independently."""
    raw = measurements_path.read_bytes()
    archive = json.loads(gzip.decompress(raw))
    if archive['protocol_sha256'] != PROTOCOL:
        raise ValueError('The measurements differ from the arm-reference protocol')
    scores = {}
    for name, source in _models().items():
        row = archive['cases'][name]
        if row['model_sha256'] != source.digest:
            raise ValueError('The area measurement uses a different structure')
        if name == 'moved':
            _, _, windows = landmarks('moved_neck', source)
            expected = windows['east'][0]
        elif name == 'shifted':
            expected = Fraction(35, 128)
        else:
            expected = H
        phases = {}
        for phase, measurement in row['phases'].items():
            decision_scores = {}
            for kind in ('without_stability', 'with_stability'):
                index = measurement.get(kind, {}).get('index')
                if index is None:
                    decision_scores[kind] = 'unresolved'
                    continue
                intervals = measurement['sections'][index]['enclosures_nm']
                match = any(
                    Fraction(a) <= expected <= Fraction(b) for a, b in intervals
                )
                decision_scores[kind] = 'matched' if match else 'misplaced'
            phases[phase] = decision_scores
        scores[name] = dict(expected_nm=str(expected), phases=phases)
        if name in INPUTS:
            scores[name]['geometry'] = _geometry(source)
    return dict(
        schema='topomt.benchlab.chamber-arm-reference.evaluation/1',
        measurements_sha256=sha256(raw).hexdigest(),
        cases=scores,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    stage = parser.add_mutually_exclusive_group()
    stage.add_argument('--measure', type=Path)
    stage.add_argument('--evaluate', type=Path)
    stage.add_argument('--model', choices=INPUTS)
    parser.add_argument(
        '--case',
        choices=('moved', 'serial', 'adjacent', 'shifted', 'short', 'taper'),
        help='Measure one case for a pilot',
    )
    args = parser.parse_args()
    if args.model:
        data = reserved_model(args.model).to_record()
        args.output.write_text(json.dumps(data, indent=1, sort_keys=True) + '\n')
    elif args.measure:
        _write(args.output, measure(args.measure, selected_case=args.case))
    elif args.evaluate:
        _write(args.output, evaluate(args.evaluate))
    else:
        _write(args.output, locate())
