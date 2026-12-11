"""Test bounded local evidence for a chamber window on closely spaced necks."""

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
from devtools.benchlab.chamber_arm_reference import H, _decide, _geometry
from devtools.benchlab.chamber_arm_width import _relation
from devtools.benchlab.chamber_boundary_reference import _serial_landmarks
from devtools.benchlab.chamber_longitudinal_profile import CASE as PROFILE_CASE
from devtools.benchlab.chamber_longitudinal_profile import INPUT as PROFILE_INPUT
from devtools.benchlab.chamber_longitudinal_profile import (
    _bounds,
    _observe,
    _refined_phases,
    _score,
    mixed_model,
)
from devtools.benchlab.chamber_minimum_refinement import Interval
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.offset_window_evaluation import _open_component_receiving
from devtools.benchlab.probe_access_volumes import native_data
from devtools.reference_validator.model import Box, Model, point

CASE = PROFILE_CASE.parent / 'chamber_with_nearby_tight_neck'
INPUT = '426dc578c9ae1c81361be6c2590527d68216b784efe0ac170a09d6bbe9ab8e71'
PROTOCOL = '6978748a808a82f4035068e8c9e524b4cc043287199314bd9f7e2867f0feea5d'
PROFILE_READOUT = 'b8e3748b742f23bc9f2a045fddbc55c7a858552d14194a0323650c2b692caf85'
PROFILE_EVALUATION = '76d6fdcf98979d904ffa99358802298744401424d3ffccde18a6f26d3d0a2063'
METHODS = ('preceding', 'both_spans')


def _config() -> dict:
    raw = (CASE / 'input_v1.json').read_bytes()
    cfg = json.loads(raw)
    if sha256(raw).hexdigest() != INPUT or cfg['parent_input_sha256'] != PROFILE_INPUT:
        raise ValueError('The nearby-neck input differs from its registration')
    if sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The chamber support protocol changed')
    return cfg


def nearby_model() -> Model:
    """Translate the tight local neck toward the chamber without changing radii."""
    cfg = _config()
    source = mixed_model()
    layer, near = Fraction(cfg['source_plane_nm']), Fraction(cfg['nearby_plane_nm'])
    if source.probe != Fraction(cfg['probe_nm']) or not isinstance(source.domain, Box):
        raise ValueError('The edit requires the registered probe and box')
    if not (H < near < layer < source.domain.upper[0]):
        raise ValueError(
            'The layer must stay between the first window and its old position'
        )
    if not any(a.center[0] == layer for a in source.atoms) or any(
        a.center[0] == near for a in source.atoms
    ):
        raise ValueError('The move requires a populated layer and a vacant plane')
    atoms = tuple(
        replace(a, center=point((near, *a.center[1:]))) if a.center[0] == layer else a
        for a in source.atoms
    )
    return replace(source, source_sha256=INPUT, atoms=atoms)


def _smaller_interval(before: Interval, after: Interval) -> Interval:
    return min(before[0], after[0]), min(before[1], after[1])


def _scaled_references(before: Interval, after: Interval) -> dict[str, Interval]:
    lo, hi = _smaller_interval(before, after)
    return dict(
        preceding=(before[0] / 2, before[1] / 2),
        both_spans=(Fraction(9, 10) * lo, Fraction(9, 10) * hi),
    )


def _local_sections(entry: dict, spans: dict) -> dict:
    sections = entry.get('sections', [])
    means = [_bounds(spans[k]['mean_nm2']) for k in entry.get('span_keys', [])]
    comparisons: list[dict] = []
    for section, (before, after) in zip(sections, pairwise(means), strict=True):
        references = _scaled_references(before, after)
        area = _bounds(section['area_nm2'])
        comparisons.append(
            dict(
                before_mean_nm2=list(map(str, before)),
                after_mean_nm2=list(map(str, after)),
                checks={
                    k: dict(
                        reference_nm2=list(map(str, value)),
                        relation=_relation(area, value),
                    )
                    for k, value in references.items()
                },
            )
        )
    choices = {
        k: _decide([row['checks'][k]['relation'] for row in comparisons])
        for k in METHODS
    }
    return dict(
        sections=sections,
        comparisons=comparisons,
        old_profile=entry['decision'],
        pattern=entry['pattern'],
        **choices,
    )


def _receive_cases() -> tuple[dict, dict]:
    known = _read(PROFILE_CASE / 'predictions_v1.json.gz', PROFILE_READOUT)['cases']
    source = nearby_model()
    saved = _refined_phases(source)
    spans: dict[str, dict] = {}
    phases = {
        p: _observe(source, row, saved['terminal'].get(row['terminal_key'], {}), spans)
        for p, row in saved['phases'].items()
    }
    nearby = dict(model_sha256=source.digest, spans=spans, phases=phases)
    return known | {'nearby': nearby}, nearby


def predict() -> dict:
    """Apply the frozen rules without consulting the target positions."""
    _config()
    cases, nearby = _receive_cases()
    readouts = {
        name: dict(
            model_sha256=row['model_sha256'],
            phases={
                p: _local_sections(entry, row['spans'])
                for p, entry in row['phases'].items()
            },
        )
        for name, row in cases.items()
    }
    return dict(
        schema='topomt.benchlab.chamber-local-support.predictions/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        profile_sha256=PROFILE_READOUT,
        cases=readouts,
        nearby_profile=nearby,
    )


def _factor_ranges(cases: dict, targets: dict[str, Fraction]) -> dict:
    """Enclose factors that reproduce all reference choices on this panel."""
    admission = {method: Fraction() for method in METHODS}
    skip: dict[str, list[Fraction]] = {method: [] for method in METHODS}
    for name, case in cases.items():
        target = targets[name]
        for phase in case['phases'].values():
            sections = phase['sections']
            (match,) = [
                i
                for i, s in enumerate(sections)
                if any(
                    Fraction(a) <= target <= Fraction(b) for a, b in s['enclosures_nm']
                )
            ]
            for i, (section, row) in enumerate(
                zip(sections, phase['comparisons'], strict=True)
            ):
                before = _bounds(row['before_mean_nm2'])
                after = _bounds(row['after_mean_nm2'])
                area = _bounds(section['area_nm2'])
                for method, mean in (
                    ('preceding', before),
                    ('both_spans', _smaller_interval(before, after)),
                ):
                    if i == match:
                        admission[method] = max(admission[method], area[1] / mean[0])
                    else:
                        skip[method].append(area[0] / mean[1])
                if i == match:
                    break
    result = {}
    for method in METHODS:
        cap = min(skip[method]) if skip[method] else None
        result[method] = dict(
            lower_inclusive=str(admission[method]),
            upper_exclusive=str(cap) if cap is not None else None,
            has_solution=cap is None or admission[method] < cap,
        )
    return result


def evaluate(path: Path) -> dict:
    """Check the reserved local reference and score every chamber choice."""
    cfg = _config()
    raw = path.read_bytes()
    predicted = json.loads(gzip.decompress(raw))
    if (
        predicted['input_sha256'],
        predicted['protocol_sha256'],
        predicted['profile_sha256'],
    ) != (INPUT, PROTOCOL, PROFILE_READOUT):
        raise ValueError('The comparison must receive the registered predictions')
    known = _read(PROFILE_CASE / 'evaluation_v1.json.gz', PROFILE_EVALUATION)['cases']
    source = nearby_model()
    if predicted['cases']['nearby']['model_sha256'] != source.digest:
        raise ValueError('The reserved geometry changed after prediction')
    targets = {n: Fraction(row['expected_nm']) for n, row in known.items()}
    targets['nearby'] = Fraction(cfg['reference_window_nm'])
    results = {}
    for n, row in predicted['cases'].items():
        target = targets[n]
        scores = {
            phase: {
                method: _score(entry, method, target)
                for method in ('old_profile', *METHODS)
            }
            for phase, entry in row['phases'].items()
        }
        results[n] = dict(expected_nm=str(target), phases=scores)
    cfg_span = Fraction(cfg['reference_axial_neighborhood_half_width_nm'])
    qualified = _geometry(source, window_span=cfg_span)
    if Fraction(qualified['east_window']['distance_nm']) != targets['nearby']:
        raise ValueError(
            'The section and the chamber reference disagree on the registered plane'
        )
    box, _, _ = _serial_landmarks(source)
    receiving = _open_component_receiving(
        source, box, native_data(source, backend='python'), qualified['hull']
    )
    radii = _certify_critical_radii(
        source,
        H,
        dict(
            window=targets['nearby'],
            moved_neck=Fraction(cfg['nearby_plane_nm']),
            third=3 * H,
            mouth=4 * H,
        ),
    )
    return dict(
        schema='topomt.benchlab.chamber-local-support.reference/1',
        predictions_sha256=sha256(raw).hexdigest(),
        cases=results,
        held_out=qualified,
        held_out_components=receiving,
        critical_radii_nm=radii,
        panel_factor_ranges=_factor_ranges(predicted['cases'], targets),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    stage = parser.add_mutually_exclusive_group()
    stage.add_argument('--evaluate', type=Path)
    stage.add_argument('--model', action='store_true')
    args = parser.parse_args()
    if args.model:
        args.output.write_text(
            json.dumps(nearby_model().to_record(), indent=1, sort_keys=True) + '\n'
        )
    else:
        _write(args.output, evaluate(args.evaluate) if args.evaluate else predict())
