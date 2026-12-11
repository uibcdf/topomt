"""Vary the chamber-side span start while keeping the section rule fixed."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_arm_reference import H, _decide, _geometry, _models
from devtools.benchlab.chamber_arm_width import _relation
from devtools.benchlab.chamber_boundary_reference import (
    _covered_grid_plane,
    _serial_landmarks,
)
from devtools.benchlab.chamber_local_support import CASE as NEARBY_CASE
from devtools.benchlab.chamber_local_support import _local_sections, nearby_model
from devtools.benchlab.chamber_longitudinal_profile import (
    _bounds,
    _mean,
    _observe,
    _refined_phases,
    _score,
    mixed_model,
)
from devtools.benchlab.chamber_minimum_refinement import Interval
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.neck_control_predictions import INPUT as PARENT
from devtools.benchlab.neck_control_predictions import model as control_model
from devtools.benchlab.offset_window_evaluation import _open_component_receiving
from devtools.benchlab.probe_access_volumes import native_data
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free

CASE = NEARBY_CASE.parent / 'chamber_with_two_internal_necks'
INPUT = '437b4f0334d0f65c67856ea658833704483050c0fa9f49e25c1425d25d36747d'
PROTOCOL = '5bcb19d9de10b9831fc2fddf183007e68e9a9057a8d4b673a94e2d0a490608be'
LOCAL = 'a25a3551f80ac141802c90e87e0489c2ec60c6758f32c83ae9a64cc6ab1ce128'
VERDICTS = '948828b9694e1cb37b5af0b51c9534468a7218eb409adb4e07b129ca39aa8bb0'
BASELINE = H / 2


def _config() -> dict:
    raw = (CASE / 'input_v1.json').read_bytes()
    cfg = json.loads(raw)
    if sha256(raw).hexdigest() != INPUT or cfg['parent_input_sha256'] != PARENT:
        raise ValueError('The multi-neck geometry differs from its registration')
    if sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The inner-anchor protocol changed')
    return cfg


def internal_model() -> Model:
    """Widen the vertical caps at the first two east constrictions."""
    cfg = _config()
    source = control_model('long_arm', float(Fraction(cfg['open_probe_nm'])))
    radii = {
        point((Fraction(x), 0, z)): Fraction(r)
        for x, r in cfg['east_cap_radii_nm'].items()
        for z in (-H, H)
    }
    if len(radii) != 4 or not radii.keys() <= {a.center for a in source.atoms}:
        raise ValueError('Both internal planes require their two vertical wall atoms')
    atoms = tuple(
        replace(a, radius=radii[a.center]) if a.center in radii else a
        for a in source.atoms
    )
    return replace(source, atoms=atoms, source_sha256=INPUT)


def _adjust_volume(
    total: Interval, parts: list[Interval], *, subtract: bool
) -> Interval:
    lower = sum((a for a, _ in parts), Fraction())
    upper = sum((b for _, b in parts), Fraction())
    if subtract:
        if total[1] < lower:
            raise ArithmeticError('The removed slabs exceed the verified volume')
        return max(Fraction(), total[0] - upper), total[1] - lower
    return total[0] + lower, total[1] + upper


def _consensus(choices: list[int | None]) -> int | None:
    unique = set(choices)
    return next(iter(unique)) if len(unique) == 1 else None


def _subdivide_starts(source: Model, starts: list[Fraction]) -> dict:
    slabs = {}
    for low, high in pairwise(starts):
        measured = _mean(source, low, high)
        slabs[f'{low},{high}'] = measured['volumes'][0]
    return slabs


def _sweep(entry: dict, starts: list[Fraction], slabs: dict) -> dict:
    sections = entry['sections']
    if not sections:
        return dict(
            sections=[],
            by_start={
                str(a): dict(status='no_constriction', index=None) for a in starts
            },
            consensus=dict(status='no_constriction', index=None),
        )
    stop = Fraction(sections[0]['enclosures_nm'][0][0])
    comparisons = entry['comparisons']
    base = _bounds(comparisons[0]['before_mean_nm2'])
    total = base[0] * (stop - BASELINE), base[1] * (stop - BASELINE)
    other_relations = [c['checks']['preceding']['relation'] for c in comparisons[1:]]
    area = _bounds(sections[0]['area_nm2'])
    choices: dict[str, dict] = {}
    for start in starts:
        if start >= stop:
            choices[str(start)] = dict(
                status='start_intersects_constriction', index=None
            )
            continue
        left, right = sorted((start, BASELINE))
        parts = [
            _bounds(slabs[f'{a},{b}']['volume_nm3'])
            for a, b in pairwise(starts)
            if left <= a < b <= right
        ]
        lo, hi = _adjust_volume(total, parts, subtract=start > BASELINE)
        length = stop - start
        mean = lo / length, hi / length
        relation = _relation(area, (mean[0] / 2, mean[1] / 2))
        decision = _decide([relation, *other_relations])
        if start == BASELINE and decision != entry['preceding']:
            raise ArithmeticError('The original anchor must replay its decision')
        choices[str(start)] = dict(
            decision, first_mean_nm2=list(map(str, mean)), first_relation=relation
        )
    common = _consensus([row['index'] for row in choices.values()])
    return dict(
        sections=sections,
        by_start=choices,
        first_stop_nm=str(stop),
        consensus=dict(
            status='unanimous' if common is not None else 'unresolved', index=common
        ),
    )


def _new_case(source: Model) -> dict:
    received = _refined_phases(source)
    spans: dict[str, dict] = {}
    phases = {}
    for phase, entry in received['phases'].items():
        longitudinal = _observe(
            source, entry, received['terminal'].get(entry['terminal_key'], {}), spans
        )
        phases[phase] = _local_sections(longitudinal, spans)
    return dict(model_sha256=source.digest, phases=phases)


def predict(*, pilot: bool = False) -> dict:
    """Measure the closed set of starts before using any target positions."""
    starts = sorted(Fraction(x) for x in _config()['preceding_starts_nm'])
    if BASELINE not in starts or len(set(starts)) != len(starts):
        raise ValueError('The sweep needs the original start and unique alternatives')
    prior = _read(NEARBY_CASE / 'predictions_v1.json.gz', LOCAL)['cases']
    models = _models() | dict(
        mixed=mixed_model(), nearby=nearby_model(), internal=internal_model()
    )
    rows = {}
    for name, source in models.items():
        if pilot and name != 'moved':
            continue
        entry = _new_case(source) if name == 'internal' else prior[name]
        if entry['model_sha256'] != source.digest:
            raise ValueError('The received sections use a different model')
        slabs = _subdivide_starts(source, starts)
        rows[name] = dict(
            model_sha256=source.digest,
            start_slabs=slabs,
            phases={
                p: _sweep(row, starts, slabs) for p, row in entry['phases'].items()
            },
        )
    return dict(
        schema='topomt.benchlab.chamber-anchor-sensitivity.predictions/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        prior_predictions_sha256=LOCAL,
        starts_nm=list(map(str, starts)),
        cases=rows,
    )


def _independent_geometry(source: Model, target: Fraction) -> dict:
    cfg = _config()
    open_case = _geometry(source, east_window_nm=target)
    larger = replace(source, probe=Fraction(cfg['larger_probe_nm']))
    path = [point([Fraction(v) for v in x]) for x in cfg['high_probe_path_nm']]
    certified_path = all(segment_is_free(larger, a, b) for a, b in pairwise(path))
    covered = _covered_grid_plane(larger, target, H)
    hull = _measure(larger, {'center': path[0], 'past_internal_necks': path[-1]})
    a, b = hull['locations']['center'], hull['locations']['past_internal_necks']
    trapped = (
        a['free']
        and b['free']
        and a['region'] == b['region']
        and not hull['incidence'][a['region']]
    )
    chamber, _, _ = _serial_landmarks(source)
    larger_box = Box(chamber.lower, point((target, *chamber.upper[1:])))
    receiving = _open_component_receiving(
        larger, larger_box, native_data(larger, backend='python'), hull
    )
    return dict(
        open_probe=open_case,
        high_probe_nm=str(larger.probe),
        high_path_free=certified_path,
        high_window_covered=covered,
        high_hull=hull,
        high_native_components=receiving,
        high_center_and_path_end_enclosed=trapped,
    )


def evaluate(path: Path) -> dict:
    """Score the interval choices and certify chamber continuity at two probes."""
    raw = path.read_bytes()
    predictions = json.loads(gzip.decompress(raw))
    if (
        predictions['input_sha256'],
        predictions['protocol_sha256'],
        predictions['prior_predictions_sha256'],
    ) != (INPUT, PROTOCOL, LOCAL):
        raise ValueError('The anchor sweep differs from the registered experiment')
    previous = _read(NEARBY_CASE / 'evaluation_v1.json.gz', VERDICTS)['cases']
    source = internal_model()
    if predictions['cases']['internal']['model_sha256'] != source.digest:
        raise ValueError('The geometry changed after the start sweep')
    target = Fraction(_config()['east_window_nm'])
    cases = {}
    for name, case in predictions['cases'].items():
        expected = (
            target if name == 'internal' else Fraction(previous[name]['expected_nm'])
        )
        phases = {}
        for phase, entry in case['phases'].items():
            choices = dict(
                sections=entry['sections'],
                consensus=entry['consensus'],
                **entry['by_start'],
            )
            phases[phase] = {
                key: _score(choices, key, expected)
                for key in (*predictions['starts_nm'], 'consensus')
            }
        cases[name] = dict(expected_nm=str(expected), phases=phases)
    return dict(
        schema='topomt.benchlab.chamber-anchor-sensitivity.reference/1',
        predictions_sha256=sha256(raw).hexdigest(),
        cases=cases,
        internal_geometry=_independent_geometry(source, target),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    stage = parser.add_mutually_exclusive_group()
    stage.add_argument('--evaluate', type=Path)
    stage.add_argument('--pilot', action='store_true')
    stage.add_argument('--model', action='store_true')
    args = parser.parse_args()
    if args.model:
        args.output.write_text(
            json.dumps(internal_model().to_record(), indent=1, sort_keys=True) + '\n'
        )
    else:
        _write(
            args.output,
            evaluate(args.evaluate) if args.evaluate else predict(pilot=args.pilot),
        )
