"""Compare frozen connection-closure predictions to existing physical references."""

import argparse
from fractions import Fraction
from pathlib import Path

from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.closing_connection_refinement import COARSE
from devtools.benchlab.closing_connection_refinement import (
    PROTOCOL as REFINEMENT_PROTOCOL,
)
from devtools.benchlab.closing_connections import BASELINE, PROTOCOL, source_model
from devtools.benchlab.elbow_evaluation import _score_open
from devtools.benchlab.elbow_evaluation import landmarks as elbow_landmarks
from devtools.benchlab.four_window_chamber_study import _agree
from devtools.benchlab.geometric_vote_evaluation import ELBOW_REFERENCE, NECK_REFERENCE
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.unequal_necks import _bounds
from devtools.benchlab.whole_region_limit import GEOMETRIC_SCORES, _extent
from topomt.tools.features import FeatureExtentReference

PREDICTIONS = COARSE
REFINED = 'f7728eb5a5bf53f11ca83f1ae9a1e902583d4293e7e948d6f21b8865310bc3d8'
REGIONAL_LIMIT = '7476f9116215164ef10247d863a5ac3218cbbe8a2ae7a74684facdbdadcd8978'
EARLIER_LIMITS = '4556ab0c9b63b53fb504a1b8a0e9724314ea3c0a49cbb20ee398ae0869c88d93'


def _regional_reference(saved: dict) -> FeatureExtentReference:
    parts = {
        int(i): tuple(
            tuple(map(Fraction, row[k])) for k in ('inside_nm3', 'outside_nm3')
        )
        for i, row in saved['regions'].items()
    }
    key = saved['result_key'] + '/regions'
    return FeatureExtentReference(
        parts, unit='nm**3', support_key=key, reference_key=saved['reference_key']
    )


def _regional_measure(
    saved: dict, old_ids: list, new_ids: list, baseline: dict
) -> dict:
    ref = _regional_reference(saved)
    key = saved['result_key'] + '/regions'
    old = _extent(ref.compare(old_ids, support_key=key))
    if any(not _agree(old[k], baseline[k]) for k in ('captured', 'missed', 'excess')):
        raise ValueError(
            'The frozen regional volumes must recover the original support'
        )
    candidate = _extent(ref.compare(new_ids, support_key=key))
    return dict(
        status='measured', error=candidate.pop('symmetric_difference'), **candidate
    )


def _carrier_measure(state: str, prior: dict, new_ids: list) -> dict:
    radius = prior['cuts'][0]['probe_nm']
    source = source_model(state, radius)
    if state in ('near_elbow', 'far_elbow'):
        box, _, _ = elbow_landmarks(state)
        frozen = _read('elbow_reference_v1.json.gz', ELBOW_REFERENCE)
    else:
        box, _, _ = landmarks(state, source)
        frozen = _read('neck_reference_v1.json.gz', NECK_REFERENCE)
    cut = frozen['states'][state]['cuts'][0]
    data = native_data(source, backend='python')
    if (
        source.digest != cut['hull']['model_sha256']
        or data.dfn.parameters['result_key'] != prior['cuts'][0]['result_key']
    ):
        raise ValueError(
            f'Scoring received a different model or open graph for {state}'
        )
    candidate = dict(prior, supports={'closing_connections': new_ids})
    return _score_open(source, box, data, candidate, cut)['scores'][
        'closing_connections'
    ]


def _comparison(baseline: dict, measured: dict) -> dict:
    if baseline['status'] != 'measured' or measured['status'] != 'measured':
        return dict(outcome='unresolved')
    b_lo, b_hi = map(Fraction, baseline['error'])
    n_lo, n_hi = map(Fraction, measured['error'])
    lo, hi = n_lo - b_hi, n_hi - b_lo
    outcome = 'unresolved'
    if hi < 0:
        outcome = 'reduced'
    elif lo > 0:
        outcome = 'increased'
    elif hi <= 0:
        outcome = 'no_increase'
    return dict(outcome=outcome, error_change_nm3=_bounds(lo, hi))


def evaluate(*, refined: bool = False) -> dict:
    """Measure the registered additions without modifying them or the baseline."""
    if refined:
        predicted = _read('closing_connections_refined_v1.json.gz', REFINED)
        if predicted['coarse_predictions_sha256'] != PREDICTIONS:
            raise ValueError('The refinement must use the frozen original intervals')
        digest, protocol = REFINED, REFINEMENT_PROTOCOL
    else:
        predicted = _read('closing_connections_predictions_v1.json.gz', PREDICTIONS)
        digest, protocol = PREDICTIONS, PROTOCOL
    if (predicted['baseline_sha256'], predicted['protocol_sha256']) != (
        BASELINE,
        protocol,
    ) or predicted['backends'] != ['python', 'rust']:
        raise ValueError(
            'Scoring requires frozen predictions from both registered backends'
        )
    baseline = _read('geometric_votes_predictions_v1.json.gz', BASELINE)['states']
    scores = _read('geometric_votes_scores_v1.json.gz', GEOMETRIC_SCORES)
    regional = _read('whole_region_limit_v1.json', EARLIER_LIMITS)['states']
    south = _read('south_offset_region_limit_v1.json', REGIONAL_LIMIT)
    if (
        scores['predictions_sha256'] != BASELINE
        or south['predictions_sha256'] != BASELINE
        or predicted['states'].keys() != baseline.keys()
    ):
        raise ValueError('Reference inventories use a different baseline')
    regional['held_out'] = south['result']
    states = {}
    for state, observed in predicted['states'].items():
        if observed['status'] != 'measured':
            states[state] = dict(
                outcome='unresolved', prediction_status=observed['status']
            )
            continue
        prior, scored = baseline[state], scores['states'][state]
        original = scored['scores']['relative_or_tied']
        old_ids = prior['supports']['relative_or_tied']
        added, selected = observed['added'], observed['selected']
        if (
            set(old_ids).intersection(added)
            or sorted(set(old_ids).union(added)) != selected
            or not scored['qualified_geometry']
        ):
            raise ValueError(
                f'The frozen candidate or physical control is inconsistent for {state}'
            )
        compared_regions = (
            {i: row['location'] for i, row in regional[state]['regions'].items()}
            if state in regional
            else {i: row['location'] for i, row in scored['ties'].items()}
        )
        row = dict(
            added=added,
            added_locations={
                i: compared_regions.get(str(i), 'unresolved') for i in added
            },
            connected=observed['connected_groups'] == [selected],
            baseline=original,
        )
        if not added:
            row.update(
                outcome='same_support', candidate=original, error_change_nm3=['0', '0']
            )
        else:
            if state in regional:
                if prior['cuts'][0]['result_key'] != regional[state]['result_key']:
                    raise ValueError(
                        'Regional measurements do not belong to the frozen graph'
                    )
                candidate = _regional_measure(
                    regional[state], old_ids, selected, original
                )
            else:
                candidate = _carrier_measure(state, prior, selected)
            row.update(candidate=candidate, **_comparison(original, candidate))
        states[state] = row
    transfer = (
        all(row.get('connected') for row in states.values())
        and all(states[s]['outcome'] == 'reduced' for s in ('offset', 'held_out'))
        and all(
            states[s]['outcome'] in ('same_support', 'reduced', 'no_increase')
            for s in states.keys() - {'offset', 'held_out'}
        )
    )
    return dict(
        schema='topomt.benchlab.closing-connections.scores/1',
        predictions_sha256=digest,
        baseline_scores_sha256=GEOMETRIC_SCORES,
        regional_receipts=dict(earlier=EARLIER_LIMITS, south=REGIONAL_LIMIT),
        carrier_receipts=dict(neck=NECK_REFERENCE, elbows=ELBOW_REFERENCE),
        transfer_passes=transfer,
        unit='nm**3',
        states=states,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--refined', action='store_true')
    args = parser.parse_args()
    _write(args.output, evaluate(refined=args.refined))
