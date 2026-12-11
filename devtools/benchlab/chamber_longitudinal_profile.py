"""Measure constriction sequences and use local free area along an axial arm."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab.adjacent_chamber_necks import _certify_critical_radii
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_arm_reference import (
    INPUTS,
    PHASES,
    SHORT,
    TOLERANCE,
    H,
    _decide,
    _geometry,
    _models,
    _phase,
    reserved_model,
)
from devtools.benchlab.chamber_arm_width import _relation
from devtools.benchlab.chamber_boundary_area import area_bounds
from devtools.benchlab.chamber_boundary_sections import _rectangle, profile
from devtools.benchlab.chamber_minimum_refinement import Interval, _measure_grid
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.volume_request import VolumeRequest

CASE = SHORT.parent / 'chamber_with_taper_and_local_neck'
INPUT = '31cefeaac4c964191b5b75e5bec8a30b07deffdb5fcdcb9ddba05f3e627e85fa'
PROTOCOL = 'ea5952fe6b53be2dec98960fa69e36d24f75cc188083bf44f3cb87ea855bfa53'
MEASUREMENTS = 'cbd6f58b280f0a5707bf708b0fce7fb60a4e546f4a552c7058de6d0a1131fd9e'
EVALUATION = '580b9aea55cacc9331a0669584ad30725838656b005fe640784971e1ead38f26'


def _configuration() -> dict:
    data = (CASE / 'input_v1.json').read_bytes()
    cfg = json.loads(data)
    if (
        sha256(data).hexdigest() != INPUT
        or cfg['parent_input_sha256'] != INPUTS['taper']
    ):
        raise ValueError('The reserve geometry differs from its registration')
    if sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The width-profile protocol changed')
    return cfg


def mixed_model() -> Model:
    """Add a local bottleneck upstream of the tapered arm's narrow outlet."""
    cfg = _configuration()
    source = reserved_model('taper')
    if source.probe != Fraction(cfg['probe_nm']):
        raise ValueError('The probe must match the tapered control')
    plane = Fraction(cfg['east_neck_plane_nm'])
    sites = {
        point((plane, u * H, v * H)) for u, v in ((-1, 0), (1, 0), (0, -1), (0, 1))
    }
    if not sites <= {a.center for a in source.atoms}:
        raise ValueError('The registered neck plane requires four cardinal wall atoms')
    radius = Fraction(cfg['cardinal_radius_nm'])
    return replace(
        source,
        source_sha256=INPUT,
        atoms=tuple(
            replace(a, radius=radius) if a.center in sites else a for a in source.atoms
        ),
    )


def _step(a: Interval, b: Interval) -> str:
    lower, upper = 1 - TOLERANCE, 1 + TOLERANCE
    if b[1] < lower * a[0]:
        return 'down'
    if b[0] > upper * a[1]:
        return 'up'
    if lower * a[1] <= b[0] <= b[1] <= upper * a[0]:
        return 'comparable'
    return 'unresolved'


def _profile_type(steps: list[str]) -> str:
    if not steps or 'unresolved' in steps:
        return 'unresolved'
    changes = [s for s in steps if s != 'comparable']
    if 'up' not in changes:
        return 'sustained_narrowing' if len(changes) >= 2 else 'terminal_control'
    if 'down' not in changes:
        return 'widening'
    return 'mixed' if 'down' in changes[changes.index('up') :] else 'recovery'


def _mean(source: Model, start: Fraction, end: Fraction) -> dict:
    if end <= start:
        raise ValueError('A span requires positive axial length')
    half = H / 2
    sleeve = Box(point((start, -half, -half)), point((end, half, half)))
    checked = _measure(
        replace(source, domain=sleeve),
        {},
        VolumeRequest(absolute_nm3=Fraction(1, 10**9)),
    )
    mean = [str(Fraction(v) / (end - start)) for v in checked['volume_nm3']]
    return dict(
        bounds_nm=list(map(str, (start, end))), mean_nm2=mean, volumes=[checked]
    )


def _bounds(values: list[str]) -> Interval:
    lo, hi = values
    return Fraction(lo), Fraction(hi)


def _decisions(
    pattern: str, terminal: dict, areas: list[Interval], means: list[Interval]
) -> tuple[list, dict]:
    if pattern == 'sustained_narrowing':
        supports = means
    elif pattern == 'recovery':
        supports = [means[-1]] * len(areas)
    elif pattern == 'terminal_control' and terminal['stability'] == 'stable':
        supports = [_bounds(terminal['mean_nm2'])] * len(areas)
    else:
        return [], dict(status='unresolved_arm_reference', index=None)
    relations = [
        _relation(section, arm) for section, arm in zip(areas, supports, strict=True)
    ]
    comparisons = [
        dict(mean_nm2=list(map(str, value)), relation=relation)
        for value, relation in zip(supports, relations, strict=True)
    ]
    return comparisons, _decide(relations)


def _observe(
    source: Model, phase: dict, terminal: dict, spans: dict[str, dict]
) -> dict:
    if not isinstance(source.domain, Box):
        raise ValueError('The longitudinal sleeve needs the registered hull')
    if phase['status'] != 'measured':
        return dict(
            pattern='unresolved', decision=dict(status=phase['status'], index=None)
        )
    end = source.domain.upper[0]
    sections = phase['sections']
    positions = [
        _bounds([s['enclosures_nm'][0][0], s['enclosures_nm'][-1][-1]])
        for s in sections
    ]
    pairs = list(
        zip(
            [H / 2] + [b for _, b in positions],
            [a for a, _ in positions] + [end],
            strict=True,
        )
    )
    if any(b <= a for a, b in pairs):
        return dict(
            pattern='unresolved', decision=dict(status='no_positive_span', index=None)
        )
    keys = []
    for a, b in pairs:
        key = f'{a},{b}'
        keys.append(key)
        if key in spans:
            continue
        if terminal['bounds_nm'] == list(map(str, (a, b))):
            spans[key] = {k: terminal[k] for k in ('bounds_nm', 'mean_nm2', 'volumes')}
        else:
            spans[key] = _mean(source, a, b)
    mouth = area_bounds(source, _rectangle(0, end, H / 2, H / 2))
    areas = [_bounds(section['area_nm2']) for section in sections]
    steps = [_step(left, right) for left, right in pairwise([*areas, mouth])]
    pattern = _profile_type(steps)
    following_means = [_bounds(spans[key]['mean_nm2']) for key in keys[1:]]
    comparisons, decision = _decisions(pattern, terminal, areas, following_means)
    return dict(
        pattern=pattern,
        changes=steps,
        sections=sections,
        span_keys=keys,
        mouth_nm=str(end),
        mouth_area_nm2=list(map(str, mouth)),
        comparisons=comparisons,
        decision=decision,
        prior_raw=phase['without_stability'],
        prior_stable=phase['with_stability'],
    )


def _refined_phases(source: Model) -> dict:
    terminal: dict[str, dict] = {}
    phases = {}
    for phase in PHASES:
        samples = profile(source, H, phase=Fraction(phase))['east']
        minima = _measure_grid(source, H, {'east': samples})['east']
        phases[phase] = _phase(source, minima, terminal)
    return dict(model_sha256=source.digest, terminal=terminal, phases=phases)


def predict(*, selected: str | None = None) -> dict:
    """Measure all profiles before comparing chamber decisions to the targets."""
    _configuration()
    old = _read(SHORT / 'measurements_v1.json.gz', MEASUREMENTS)['cases']
    models = _models()
    models['mixed'] = mixed_model()
    results = {}
    for name, source in models.items():
        if selected is not None and name != selected:
            continue
        prior = _refined_phases(source) if name == 'mixed' else old[name]
        if source.digest != prior['model_sha256']:
            raise ValueError(
                'The profile and saved input describe different geometries'
            )
        spans: dict[str, dict] = {}
        phases = {
            tag: _observe(
                source, row, prior['terminal'].get(row['terminal_key'], {}), spans
            )
            for tag, row in prior['phases'].items()
        }
        results[name] = dict(model_sha256=source.digest, spans=spans, phases=phases)
    return dict(
        schema='topomt.benchlab.chamber-longitudinal-profile.prediction/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        prior_measurements_sha256=MEASUREMENTS,
        cases=results,
    )


def _score(entry: dict, key: str, target: Fraction) -> str:
    j = entry.get(key, {}).get('index')
    if j is None:
        return 'unresolved'
    found = any(
        Fraction(a) <= target <= Fraction(b)
        for a, b in entry['sections'][j]['enclosures_nm']
    )
    return 'matched' if found else 'misplaced'


def evaluate(path: Path) -> dict:
    """Check the mixed profile geometry and evaluate all window predictions."""
    raw = path.read_bytes()
    archive = json.loads(gzip.decompress(raw))
    if (
        archive['input_sha256'],
        archive['protocol_sha256'],
        archive['prior_measurements_sha256'],
    ) != (INPUT, PROTOCOL, MEASUREMENTS):
        raise ValueError('The prediction differs from the registered profile study')
    old = _read(SHORT / 'evaluation_v1.json.gz', EVALUATION)['cases']
    source = mixed_model()
    rows = {}
    for name, case in archive['cases'].items():
        expected = H if name == 'mixed' else Fraction(old[name]['expected_nm'])
        phases = {
            tag: dict(
                pattern=entry['pattern'],
                window=_score(entry, 'decision', expected),
                raw_mean=_score(entry, 'prior_raw', expected),
                stable_mean=_score(entry, 'prior_stable', expected),
            )
            for tag, entry in case['phases'].items()
        }
        rows[name] = dict(expected_nm=str(expected), phases=phases)
    if source.digest != archive['cases']['mixed']['model_sha256']:
        raise ValueError('The reference and prediction use different models')
    thresholds = dict(window=H, second=2 * H, third=3 * H, mouth=4 * H)
    return dict(
        schema='topomt.benchlab.chamber-longitudinal-profile.evaluation/1',
        predictions_sha256=sha256(raw).hexdigest(),
        cases=rows,
        held_out=_geometry(source),
        critical_radii_nm={
            n: _certify_critical_radii(m, H, thresholds)
            for n, m in (('taper', reserved_model('taper')), ('mixed', source))
        },
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--evaluate', type=Path)
    mode.add_argument('--model', action='store_true')
    mode.add_argument(
        '--pilot',
        choices=('moved', 'serial', 'adjacent', 'shifted', 'short', 'taper', 'mixed'),
    )
    args = parser.parse_args()
    if args.model:
        args.output.write_text(
            json.dumps(mixed_model().to_record(), indent=1, sort_keys=True) + '\n'
        )
    else:
        _write(
            args.output,
            evaluate(args.evaluate) if args.evaluate else predict(selected=args.pilot),
        )
