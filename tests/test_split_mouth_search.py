"""Exercise the selector without coordinates, atom radii or a target event."""

import pytest

from devtools.benchlab import split_mouth_search as rule
from devtools.benchlab.closing_connections import UnresolvedSweep

LEFT = [(0, 1, 2), (0, 2, 3)]
RIGHT = [(6, 7, 8)]
OPEN = [([0, 1, 2], [LEFT, RIGHT])]
SPLIT = [([11, 14], [RIGHT]), ([12, 13], [LEFT[:1]])]
LOST = [([11, 14], [RIGHT]), ([12, 13], [])]


def test_relabelled_groups_and_shrinking_mouth_get_a_second_pass():
    def query(r):
        if r <= 0.25:
            return OPEN
        return SPLIT if r < 0.25 + 2**-24 else LOST

    result = rule.scan(0.25, query)
    assert result['first']['status'] == 'mouth_loss'
    assert result['second']['status'] == 'throat_first'
    assert 0.25 < result['selected'] < 0.25 + 2**-24
    assert result['selected'] == result['bounds'][1]


@pytest.mark.parametrize(
    'bad',
    [
        [([1], [LEFT[:1]]), ([2], [LEFT[1:]])],
        [([1, 2], [LEFT + RIGHT])],
        [([1], [[(1, 7, 8)]]), ([2], [RIGHT])],
        [([1], [LEFT]), ([1], [RIGHT])],
        [([1], [LEFT]), ([2], [RIGHT]), ([3], [])],
    ],
)
def test_unsupported_identity_never_selects_a_cut(bad):
    result = rule.scan(0.25, lambda r: OPEN if r == 0.25 else bad)
    assert result['selected'] is None
    assert result['status'] == 'unresolved'


def test_ambiguous_initial_terminal_triangle_is_unsupported():
    with pytest.raises(UnresolvedSweep):
        rule.scan(0.25, lambda _: [([0, 1], [LEFT, LEFT[:1]])])


def test_removing_a_terminal_is_not_an_interior_cut():
    edges = {0: {1}, 1: {0, 2}, 2: {1}}
    assert rule.passage(edges, [{0}, {2}], {1}, []) is False
    assert rule.passage(edges, [{0}, {2}], set(), []) is True
    assert rule.passage(edges, [{0}, {2}], set(), [[0, 1, 1]]) is False
    with pytest.raises(UnresolvedSweep):
        rule.passage(edges, [{0}, {2}], {0}, [])
