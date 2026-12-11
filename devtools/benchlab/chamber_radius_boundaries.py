"""Distinguish loss of an exterior anchor from a chamber-facing physical cut."""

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
from devtools.benchlab.chamber_anchor_sensitivity import CASE as ANCHOR_CASE
from devtools.benchlab.chamber_anchor_sensitivity import internal_model
from devtools.benchlab.chamber_arm_reference import H, _geometry
from devtools.benchlab.chamber_boundary_sections import INPUT as SERIAL_INPUT
from devtools.benchlab.chamber_boundary_sections import (
    _rectangle,
    profile,
    section_fits,
    serial_model,
)
from devtools.benchlab.chamber_local_support import nearby_model
from devtools.benchlab.chamber_minimum_refinement import Interval, _measure_grid
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.neck_control_predictions import model as control_model
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.probe_radius_tree import _opening_id
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor

CASE = ANCHOR_CASE.parent / 'chamber_with_wide_window_and_distal_neck'
INPUT = 'd35390cb83316119a7b9bfa31d58d630128d264a33333b19dcb79ede1e9a3708'
PROTOCOL = '26162ff690f8ce45a38ec33090530aea9e51afe79940a731aba8fc8f38f80093'
ANCHOR_PREDICTIONS = '8bc32063ac122bd6faf6aad47cb63f618226f9a2c99271c8f37722dd74cde6a8'
ANCHOR_REFERENCE = '8a2117fab3331b596ec83462e88afa2a94f18cfa1fe6359368ed3ade8c0f7ced'
CASES = ('serial', 'nearby', 'moved', 'internal', 'wide')


def _config() -> dict:
    raw = (CASE / 'input_v1.json').read_bytes()
    cfg = json.loads(raw)
    if sha256(raw).hexdigest() != INPUT or cfg['parent_input_sha256'] != SERIAL_INPUT:
        raise ValueError('The reserved window geometry changed')
    if sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The radius-cut protocol changed')
    return cfg


def wide_window_model() -> Model:
    """Enlarge the proximal east window while retaining the distal collar."""
    cfg = _config()
    base = serial_model()
    if base.probe != Fraction(cfg['open_probe_nm']):
        raise ValueError('The open probe must match the parent model')
    x = Fraction(cfg['east_window_nm'])
    edited = {point((x, y * H, z * H)) for y, z in ((-1, 0), (1, 0), (0, -1), (0, 1))}
    if not edited <= {a.center for a in base.atoms}:
        raise ValueError('The wide east window needs all four cardinal atoms')
    radius = Fraction(cfg['east_window_cardinal_radius_nm'])
    return replace(
        base,
        source_sha256=INPUT,
        atoms=tuple(
            replace(a, radius=radius) if a.center in edited else a for a in base.atoms
        ),
    )


def _models() -> dict[str, Model]:
    return dict(
        serial=serial_model(),
        nearby=nearby_model(),
        moved=control_model('moved_neck', 0.09375),
        internal=internal_model(),
        wide=wide_window_model(),
    )


def _blocking_sections(states: list[str], covered: list[bool]) -> list[dict]:
    evidence = []
    following = {'other': 'separate_free', 'excluded': 'excluded'}
    for i, (blocked, (inner, outer)) in enumerate(
        zip(covered, pairwise(states), strict=True)
    ):
        if blocked and inner == 'center' and outer in following:
            evidence.append(dict(index=i, following=following[outer]))
    return evidence


def _positions(sections: list[dict]) -> list[Interval]:
    return [
        (Fraction(s['enclosures_nm'][0][0]), Fraction(s['enclosures_nm'][-1][-1]))
        for s in sections
    ]


def _witnesses(source: Model, intervals: list[Interval]) -> dict:
    if not intervals or not isinstance(source.domain, Box):
        raise ValueError(
            'The registered axial study needs constriction intervals in a box'
        )
    end = source.domain.upper[0]
    spans = [(b, c) for (_, b), (c, _) in pairwise(intervals)] + [
        (intervals[-1][1], end)
    ]
    if any(a >= b for a, b in spans):
        raise ValueError('Adjacent refined position ranges must leave a nonempty span')
    centers = {
        f'span_{i + 1}': point(((a + b) / 2, 0, 0)) for i, (a, b) in enumerate(spans)
    }
    return {'center': point((0, 0, 0)), **centers, 'east_mouth': point((end, 0, 0))}


def _state(location: dict, center: dict) -> str:
    if not location['free']:
        return 'excluded'
    if location['region'] is None or center['region'] is None:
        return 'unresolved'
    return 'center' if location['region'] == center['region'] else 'other'


def _reach_record(locations: dict, covered: list[bool], *, span_count: int) -> dict:
    core = locations['center']
    states = {name: _state(v, core) for name, v in locations.items()}
    ordered = [states['center']] + [states[f'span_{i + 1}'] for i in range(span_count)]
    evidence = _blocking_sections(ordered, covered)
    chosen = evidence[0] if len(evidence) == 1 else None
    return dict(
        witness_states=states,
        east_mouth=states['east_mouth'],
        physical_blocks=evidence,
        choice=chosen,
    )


def _native_locations(source: Model, witnesses: dict) -> dict:
    data = native_data(source, backend='python')
    locations = {}
    for name, xyz in witnesses.items():
        loc = locate_anchor(data, puw.quantity(list(xyz), 'nm'), backend='python')
        locations[name] = dict(
            free=loc['fit'] == 'free',
            region=loc['component_id'],
            opening=_opening_id(loc),
        )
    graph = data.dfn.region_graph
    if graph is None:
        raise ValueError('This study requires the strict free-region graph')
    return dict(
        result_key=data.dfn.parameters['result_key'],
        locations=locations,
        incidence=sorted(len(c['opening_ids']) for c in graph['components']),
    )


def _covered(source: Model, intervals: list[Interval]) -> list[bool]:
    box = source.domain
    if not isinstance(box, Box) or box.lower[1:] != tuple(-v for v in box.upper[1:]):
        raise ValueError(
            'This cross-section routine expects a transversely symmetric box'
        )
    return [
        not section_fits(source, _rectangle(0, (lo + hi) / 2, *box.upper[1:]))
        for lo, hi in intervals
    ]


def predict() -> dict:
    """Record native lineage and exact section coverage without reading targets."""
    cfg = _config()
    saved = _read(ANCHOR_CASE / 'predictions_v1.json.gz', ANCHOR_PREDICTIONS)['cases']
    results = {}
    for name, source in _models().items():
        if name == 'wide':
            samples = profile(source, H)['east']
            local = _measure_grid(source, H, {'east': samples})['east']
            # The refinement exposes the same enclosure field as the other cases.
            sections = local['minima']
        else:
            row = saved[name]
            if row['model_sha256'] != source.digest:
                raise ValueError(
                    'The frozen constrictions have a different source model'
                )
            sections = row['phases']['0']['sections']
        intervals = _positions(sections)
        anchors = _witnesses(source, intervals)
        cuts = {}
        for label, radius in cfg['probe_cuts_nm'].items():
            if label == 'late' and name not in ('moved', 'wide'):
                continue
            cut = replace(source, probe=Fraction(radius))
            covered = _covered(cut, intervals)
            reading = _native_locations(cut, anchors)
            cuts[label] = dict(
                probe_nm=radius,
                model_sha256=cut.digest,
                covered_planes=covered,
                dfnd=reading,
                **_reach_record(
                    reading['locations'], covered, span_count=len(intervals)
                ),
            )
        results[name] = dict(
            model_sha256=source.digest,
            intervals_nm=[list(map(str, ab)) for ab in intervals],
            witness_positions_nm={k: list(map(str, v)) for k, v in anchors.items()},
            cuts=cuts,
        )
    return dict(
        schema='topomt.benchlab.chamber-radius-boundaries.predictions/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        prior_windows_sha256=ANCHOR_PREDICTIONS,
        cases=results,
    )


def _score(row: dict | None, intervals: list[Interval], target: Fraction) -> str:
    if row is None:
        return 'unresolved'
    a, b = intervals[row['index']]
    return 'matched' if a <= target <= b else 'misplaced'


def _first_loss(rows: dict, cuts: dict) -> str | None:
    losses = [
        tag for tag, row in rows.items() if row['east_mouth'] in ('other', 'excluded')
    ]
    return min(losses, key=lambda tag: Fraction(cuts[tag]['probe_nm']), default=None)


def _evaluate_case(source: Model, value: dict, target: Fraction) -> dict:
    if value['model_sha256'] != source.digest:
        raise ValueError('The reference requires the same geometry as the prediction')
    anchors = {
        name: point(list(map(Fraction, xyz)))
        for name, xyz in value['witness_positions_nm'].items()
    }
    intervals = [(Fraction(lo), Fraction(hi)) for lo, hi in value['intervals_nm']]
    rows = {}
    for label, native in value['cuts'].items():
        cut = replace(source, probe=Fraction(native['probe_nm']))
        if cut.digest != native['model_sha256']:
            raise ValueError('The cuts must use the same probe and atoms')
        hull = _measure(cut, anchors)
        observed = _reach_record(
            hull['locations'], native['covered_planes'], span_count=len(intervals)
        )
        agree = (
            observed['witness_states'] == native['witness_states']
            and sorted(map(len, hull['incidence'].values()))
            == native['dfnd']['incidence']
        )
        rows[label] = dict(
            hull=hull,
            native_agrees=agree,
            score=_score(observed['choice'], intervals, target),
            **observed,
        )
    first_loss = _first_loss(rows, value['cuts'])
    return dict(
        expected_window_nm=str(target),
        cuts=rows,
        first_sampled_loss=first_loss,
        first_loss_score=rows[first_loss]['score'] if first_loss else 'unresolved',
    )


def evaluate(path: Path, *, selected: str | None = None) -> dict:
    """Check each native observation and score the staged boundary evidence."""
    cfg = _config()
    raw = path.read_bytes()
    saved = json.loads(gzip.decompress(raw))
    if (
        saved['input_sha256'],
        saved['protocol_sha256'],
        saved['prior_windows_sha256'],
    ) != (INPUT, PROTOCOL, ANCHOR_PREDICTIONS):
        raise ValueError('The reference received a different study')
    prior = _read(ANCHOR_CASE / 'evaluation_v1.json.gz', ANCHOR_REFERENCE)['cases']
    wide_target = Fraction(cfg['east_window_nm'])
    rows = {}
    for name, source in _models().items():
        if selected is not None and selected != name:
            continue
        target = wide_target if name == 'wide' else Fraction(prior[name]['expected_nm'])
        rows[name] = _evaluate_case(source, saved['cases'][name], target)
        rows[name]['west_contact_nm'] = _certify_critical_radii(
            source, H, {'west': -H}
        )['west']
        if name == 'wide':
            rows[name]['qualified_geometry'] = _geometry(source)
            rows[name]['east_contact_nm'] = _certify_critical_radii(
                source, H, dict(window=wide_target, intermediate=2 * H, distal=3 * H)
            )
            probe = replace(source, probe=Fraction(cfg['probe_cuts_nm']['lateral']))
            rows[name]['lateral_path_past_window_free'] = segment_is_free(
                probe, point((0, 0, 0)), point((3 * H / 2, 0, 0))
            )
    return dict(
        schema='topomt.benchlab.chamber-radius-boundaries.reference/1',
        predictions_sha256=sha256(raw).hexdigest(),
        cases=rows,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    stage = parser.add_mutually_exclusive_group()
    stage.add_argument('--evaluate', type=Path)
    stage.add_argument('--model', action='store_true')
    parser.add_argument('--case', choices=CASES)
    args = parser.parse_args()
    if args.case is not None and args.evaluate is None:
        parser.error('--case requires --evaluate')
    if args.model:
        args.output.write_text(
            json.dumps(wide_window_model().to_record(), indent=1, sort_keys=True) + '\n'
        )
    else:
        _write(
            args.output,
            evaluate(args.evaluate, selected=args.case) if args.evaluate else predict(),
        )
