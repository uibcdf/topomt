"""Check the held-out physical reference and score the frozen geometric votes."""

import argparse
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.component_scoped_evaluation import REFERENCE as OFFSET_REFERENCE
from devtools.benchlab.component_scoped_lineage import CONTROLS
from devtools.benchlab.elbow_evaluation import _four_distinct, _score_open
from devtools.benchlab.elbow_evaluation import landmarks as elbow_landmarks
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import CASE, INPUT, PROTOCOL, _write, held_out
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.neck_control_scores import _component_checks
from devtools.benchlab.offset_window import config, model
from devtools.benchlab.offset_window_evaluation import _center_mouths
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.unequal_necks import _bounds
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest

NECK_REFERENCE = '02883c7ee647455075085096d20cb84577463ec60b11b5b741e603ca50acefc9'
ELBOW_REFERENCE = '81c7de222584aef27dbe7be6549e178c4218f54955cdcbe3a35de1482e307181'
PREDICTIONS = '3163b6e31b61b49019b3a6771677018b98558272038b1f6ad95f7ee10c2d22a8'


def _predictions() -> dict:
    predicted = _read('geometric_votes_predictions_v1.json.gz', PREDICTIONS)
    if (predicted['input_sha256'], predicted['protocol_sha256']) != (INPUT, PROTOCOL):
        raise ValueError('The votes must be frozen under the registered protocol')
    return predicted


def reference() -> dict:
    """Measure the held-out chamber independently of the predicted support."""
    predicted = _predictions()['states']['held_out']
    cfg = config()
    h = Fraction(cfg['spacing_nm'])
    path = [
        point(p) for p in [(0, 0, 0), (h, -3 * h / 16, 0), (2 * h, 0, 0), (4 * h, 0, 0)]
    ]
    budget = VolumeRequest(absolute_nm3=Fraction(cfg['absolute_volume_width_nm3']))
    cuts = []
    for i, (radius, native) in enumerate(
        zip(cfg['probe_radii_nm'], predicted['cuts'], strict=True)
    ):
        source = held_out(radius)
        if radius != native['probe_nm'] or source.digest != native['model_sha256']:
            raise ValueError('The registered physical model must match the frozen cut')
        box, tips, windows = landmarks('long_arm', source)
        windows['east'] = path[1]
        hull = _measure(source, tips, budget if i == 0 else None)
        central = _measure(replace(source, domain=box), windows, budget)
        cuts.append(dict(probe_nm=radius, hull=hull, central=central))
    opened = cuts[0]
    source = held_out(cuts[0]['probe_nm'])
    return dict(
        schema='topomt.benchlab.geometric-votes.reference/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        predictions_sha256=PREDICTIONS,
        unit='nm**3',
        cuts=cuts,
        east_path_free=all(segment_is_free(source, a, b) for a, b in pairwise(path)),
        old_aperture_free=point_is_free(source, point((h, 0, 0))),
        center_has_four_mouths=_center_mouths(opened['hull']),
        one_open_central_region=_four_distinct(opened['central']),
        closed_central_boundaries=[
            c['central']['openings'] == 0 and c['central']['regions'] == 1
            for c in cuts[1:]
        ],
    )


def _evaluate_case(state, source, box, p, ref, qualified: bool) -> dict:
    base = native_data(source, backend='python')
    if base.dfn.parameters['result_key'] != p['cuts'][0]['result_key']:
        raise ValueError(f'Scoring received a different DFN for {state}')
    checks = _component_checks(source, box, p, ref, base)
    row = dict(status=p['status'], qualified_geometry=qualified, checks=checks)
    if p['status'] != 'selected':
        return row
    if not qualified or not all(c.get('identity_agrees') for c in checks[1:]):
        return dict(row, status='unqualified_chamber')
    methods = ('relative_or_tied', 'weighted', 'direct')
    supports = {k: p['supports'][k] for k in methods}
    row.update(
        _score_open(source, box, base, dict(p, supports=supports), ref['cuts'][0])
    )
    baseline = row['scores']['relative_or_tied']
    row['comparison'] = {}
    for method in methods[1:]:
        candidate = row['scores'][method]
        added = sorted(set(supports[method]) - set(supports['relative_or_tied']))
        removed = sorted(set(supports['relative_or_tied']) - set(supports[method]))
        comparison = dict(added=added, removed=removed, outcome='unresolved')
        if not added and not removed:
            comparison.update(outcome='same_support', error_change=['0', '0'])
        elif baseline['status'] == candidate['status'] == 'measured':
            b_lo, b_hi = map(Fraction, baseline['error'])
            c_lo, c_hi = map(Fraction, candidate['error'])
            lo, hi = c_lo - b_hi, c_hi - b_lo
            comparison['error_change'] = _bounds(lo, hi)
            if hi < 0:
                comparison['outcome'] = 'reduced'
            elif lo > 0:
                comparison['outcome'] = 'increased'
            elif hi <= 0:
                comparison['outcome'] = 'no_increase'
        row['comparison'][method] = comparison
    return row


def evaluate(reference_sha256: str) -> dict:
    """Score the fixed candidate sets against the seven independently checked cases."""
    p = _predictions()['states']
    held_reference = _read('geometric_votes_reference_v1.json.gz', reference_sha256)
    if (
        held_reference['input_sha256'],
        held_reference['protocol_sha256'],
        held_reference['predictions_sha256'],
    ) != (INPUT, PROTOCOL, PREDICTIONS):
        raise ValueError(
            'Held-out physical reference does not match the frozen predictions'
        )
    necks = _read('neck_reference_v1.json.gz', NECK_REFERENCE)['states']
    elbows = _read('elbow_reference_v1.json.gz', ELBOW_REFERENCE)['states']
    windows = _read('offset_window_reference_v1.json.gz', OFFSET_REFERENCE)['states']
    states = {}
    for state, fixture, _, _ in CONTROLS:
        source = fixture(state, p[state]['cuts'][0]['probe_nm'])
        if state in necks:
            box, _, _ = landmarks(state, source)
            ref = necks[state]
            qualified = _four_distinct(ref['cuts'][0]['central']) and all(
                c['central']['openings'] == 0 for c in ref['cuts'][1:]
            )
        elif state in elbows:
            box, _, _ = elbow_landmarks(state)
            ref = elbows[state]
            qualified = ref['four_open_paths'] and all(ref['closed_central_boundaries'])
        else:
            box, _, _ = landmarks('long_arm', source)
            ref = windows[state]
            qualified = (
                ref['east_path_free']
                and ref['center_has_four_mouths']
                and ref['one_open_central_region']
                and all(ref['closed_central_boundaries'])
            )
        states[state] = _evaluate_case(state, source, box, p[state], ref, qualified)
    for state, source, ref in (
        (
            'offset',
            model('offset', p['offset']['cuts'][0]['probe_nm']),
            windows['offset'],
        ),
        ('held_out', held_out(p['held_out']['cuts'][0]['probe_nm']), held_reference),
    ):
        box, _, _ = landmarks('long_arm', source)
        qualified = (
            ref['east_path_free']
            and ref['center_has_four_mouths']
            and ref['one_open_central_region']
            and all(ref['closed_central_boundaries'])
        )
        states[state] = _evaluate_case(state, source, box, p[state], ref, qualified)
    primary = {
        state: row.get('comparison', {}).get('weighted', {}).get('outcome')
        for state, row in states.items()
    }
    transfer = all(primary[s] == 'reduced' for s in ('offset', 'held_out')) and all(
        primary[s] in ('same_support', 'reduced', 'no_increase')
        for s, _, _, _ in CONTROLS
    )
    return dict(
        schema='topomt.benchlab.geometric-votes.scores/1',
        predictions_sha256=PREDICTIONS,
        references_sha256=dict(
            neck=NECK_REFERENCE,
            elbow=ELBOW_REFERENCE,
            offset=OFFSET_REFERENCE,
            held_out=reference_sha256,
        ),
        primary_transfer_passes=transfer,
        unit='nm**3',
        states=states,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('step', choices=('reference', 'score'))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.step == 'reference':
        _write(args.output, reference())
    else:
        digest = sha256(
            (CASE / 'geometric_votes_reference_v1.json.gz').read_bytes()
        ).hexdigest()
        _write(args.output, evaluate(digest))
