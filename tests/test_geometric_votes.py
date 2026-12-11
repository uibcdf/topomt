from fractions import Fraction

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
