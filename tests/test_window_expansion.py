import gzip
import json
from fractions import Fraction
from hashlib import sha256

import pytest


def test_window_expansion_reduces_only_the_registered_flanks():
    from devtools.benchlab.neck_control_predictions import model as straight
    from devtools.benchlab.window_expansion import model

    base = straight('long_arm', 0.09375)
    for state, coordinates in (
        ('one_flank', {(Fraction(1, 2), Fraction(1, 4), 0)}),
        ('both_flanks', {(Fraction(1, 2), Fraction(sign, 4), 0) for sign in (-1, 1)}),
    ):
        treatment = model(state, 0.09375)
        assert treatment.domain == base.domain and treatment.probe == base.probe
        changed = set()
        for a, b in zip(treatment.atoms, base.atoms, strict=True):
            assert a.source_id == b.source_id and a.center == b.center
            if a.radius != b.radius:
                assert a.radius * 2 == b.radius == Fraction(1, 8)
                changed.add(a.center)
        assert changed == coordinates
    with pytest.raises(ValueError, match='Unknown'):
        model('moving_window', 0.09375)


def test_window_expansion_reaches_the_flanks_that_were_obstructed():
    from devtools.benchlab.window_expansion_evaluation import _lateral_routes

    assert _lateral_routes('one_flank') == {'north': True}
    assert _lateral_routes('both_flanks') == {'north': True, 'south': True}


def test_saved_window_experiment_binds_the_scores_to_the_geometry_and_votes():
    from devtools.benchlab.four_window_chamber_reference import CASE
    from devtools.benchlab.window_expansion import INPUT, PROTOCOL
    from devtools.benchlab.window_expansion_evaluation import PREDICTIONS

    p_raw = (CASE / 'window_expansion_predictions_v1.json.gz').read_bytes()
    r_raw = (CASE / 'window_expansion_reference_v1.json.gz').read_bytes()
    prediction, reference = (json.loads(gzip.decompress(raw)) for raw in (p_raw, r_raw))
    scores = json.loads((CASE / 'window_expansion_scores_v1.json').read_bytes())
    assert PREDICTIONS == sha256(p_raw).hexdigest() == reference['predictions_sha256']
    assert scores['predictions_sha256'] == PREDICTIONS
    assert scores['reference_sha256'] == sha256(r_raw).hexdigest()
    assert prediction['input_sha256'] == reference['input_sha256'] == INPUT
    assert prediction['protocol_sha256'] == reference['protocol_sha256'] == PROTOCOL
    assert (
        prediction['states'].keys()
        == reference['states'].keys()
        == scores['states'].keys()
    )

    for state, physical in reference['states'].items():
        assert physical['four_distinct_open_mouths_and_windows']
        assert physical['open_chamber_equals_straight']['certified']
        assert all(physical['closed_central_boundaries'])
        assert all(physical['new_lateral_routes'].values())
        assert Fraction(physical['exterior_growth_nm3'][0]) > 0
        p, s = prediction['states'][state], scores['states'][state]
        assert s['status'] == p['status'] == 'selected'
        assert set(s['ties']) == set(p['votes']['relative'])
        assert set(p['supports']['equal_votes']) == {
            int(region) for region, row in s['ties'].items() if row['equal_vote']
        }
        assert s['open_unweighted_graph_matches_straight']
        assert (
            s['open_unweighted_graph_sha256']
            == scores['straight_unweighted_graph_sha256']
        )
        assert all(row['incidence_agrees'] for row in s['checks'])
        assert all(row['identity_agrees'] for row in s['checks'][1:])
        zero = ['0', '0']
        by_policy = s['scores']
        assert by_policy['relative_or_tied']['missed'] == zero
        assert by_policy['relative_or_tied']['excess'] == zero
        assert by_policy['equal_votes']['captured'] == by_policy['relative']['missed']
        assert Fraction(by_policy['equal_votes']['captured'][0]) > 0
        assert by_policy['equal_votes']['excess'] == zero
        assert len(p['supports']['equal_votes']) == 2
        assert [t['location'] for t in s['ties'].values() if not t['equal_vote']] == [
            'arm'
        ]
    growth = reference['states']
    assert Fraction(growth['both_flanks']['exterior_growth_nm3'][0]) > Fraction(
        growth['one_flank']['exterior_growth_nm3'][1]
    )
