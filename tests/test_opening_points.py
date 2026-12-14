"""Mouth maxima must survive clipping, atom checks and patch assignment."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import opening_points as search
from devtools.benchlab import throat_volumes as tube
from devtools.reference_validator.model import Atom, point


def _face():
    return [
        Atom(i, point(p), F(1, 2))
        for i, p in enumerate(((0, 0, 0), (4, 0, 0), (0, 4, 0)))
    ]


def test_closed_triangle_includes_shared_edge_and_other_atoms():
    face = _face()
    first = search.triangle_maxima(face, face)
    assert F(first['upper']['d2_nm2']) == 8
    (p,) = first['points']
    assert p['xyz_nm'] == ['2', '2', '0'] and p['ties'] == [0, 1, 2]
    assert p['attains']
    hidden = Atom(8, point((2, 2, 1)), F(1, 2))
    other = search.triangle_maxima(face, [*face, hidden])
    assert F(other['upper']['d2_nm2']) < 8
    assert len(other['points']) >= 2 and all(t['attains'] for t in other['points'])
    assert other == search.triangle_maxima(face[::-1], [hidden, *face[::-1]])


def test_other_radius_can_invalidate_an_equal_radius_bound():
    face = _face()
    other = Atom(7, point((2, 2, 1)), F(3, 4))
    result = search.triangle_maxima(face, [*face, other])
    (p,) = result['points']
    assert not p['attains'] and p['ties'] == [7]
    assert p['limit_nm'] == ['1/4', '1/4']
    with pytest.raises(ValueError):
        search.triangle_maxima([*face[:2], other], [*face, other])


@pytest.mark.parametrize('factory', [tube.parent, tube.ref])
def test_exact_square_centers_keep_both_opening_patches(factory):
    model = factory.fixture('narrow_interval')
    graph = tube.native_data(model, backend='python')
    mouths = search.openings(model, graph)
    assert len(mouths) == 2
    for row in mouths:
        (p,) = row['candidates']
        assert row['attained'] and p['attains']
        assert len(p['patch_ids']) == 2
        assert F(row['upper']['d2_nm2']) == F(9, 32)
        assert p['xyz_nm'][1:] == ['0', '0']
        assert abs(F(p['xyz_nm'][0])) == F(3, 4)
