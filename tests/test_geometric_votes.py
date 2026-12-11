from fractions import Fraction

from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.geometric_vote_evaluation import HELD_REFERENCE, PREDICTIONS
from devtools.benchlab.geometric_votes import _geometric_votes, _length_bounds


def test_geometric_votes_distinguish_equal_hops():
    adjacency = {0: {1}, 1: {0, 2}, 2: {1}}
    witnesses = {i: (Fraction(x), 0, 0) for i, x in [(0, 0), (1, 1), (2, 4)]}
    vote = _geometric_votes(adjacency, witnesses, {0}, {2}, [1], 8)[1]
    assert vote['graph_lengths'] == {'central': [256, 256], 'arm': [768, 768]}
    assert vote['direct_squared_nm2'] == {'central': '1', 'arm': '9'}
    assert vote['weighted_vote'] == vote['direct_vote'] == 'central'


def test_edge_interval_encloses_irrational_length_and_retains_exact_lengths():
    assert _length_bounds(Fraction(9, 4), 8) == (384, 384)
    lo, hi = _length_bounds(Fraction(2), 8)
    assert hi == lo + 1
    assert Fraction(lo, 256) ** 2 < 2 < Fraction(hi, 256) ** 2


def test_geometric_vote_transfer_keeps_the_two_offset_counterexamples():
    predictions = _read('geometric_votes_predictions_v1.json.gz', PREDICTIONS)
    reference = _read('geometric_votes_reference_v1.json.gz', HELD_REFERENCE)
    scores = _read(
        'geometric_votes_scores_v1.json.gz',
        '89e6168bba99b0e9fce33d2fce4942ec7d90c0dcbdff676124aaa20cb940edf5',
    )
    assert (
        scores['predictions_sha256'] == reference['predictions_sha256'] == PREDICTIONS
    )
    assert scores['references_sha256']['held_out'] == HELD_REFERENCE
    assert not scores['primary_transfer_passes']
    assert len(scores['states']) == len(predictions['states']) == 7
    for name, row in scores['states'].items():
        assert row['status'] == 'selected' and row['qualified_geometry']
        assert all(cut['identity_agrees'] for cut in row['checks'][1:])
        pred = predictions['states'][name]
        assert pred['supports']['weighted'] == pred['supports']['direct']
        assert row['comparison']['weighted'] == row['comparison']['direct']
        if name != 'offset':
            assert row['comparison']['weighted']['outcome'] == 'increased'
    offset = scores['states']['offset']
    assert offset['ties']['4']['location'] == 'central'
    assert offset['comparison']['weighted']['outcome'] == 'same_support'
    assert (
        predictions['states']['offset']['geometric_votes']['4']['weighted_vote']
        == 'arm'
    )
    held = scores['states']['held_out']
    supports = predictions['states']['held_out']['supports']
    assert supports['nearer'] == supports['relative_or_tied']
    assert held['ties']['3']['location'] == 'arm'
    assert held['comparison']['weighted']['added'] == [3]
    assert (
        held['scores']['weighted']['missed']
        == held['scores']['relative_or_tied']['missed']
    )
    lo, hi = map(Fraction, held['comparison']['weighted']['error_change'])
    assert 0 < lo <= hi
