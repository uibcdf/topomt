"""Analytic controls for normalized shape and unresolved directions."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import moment_flux as flux
from devtools.benchlab import shape_bounds as shape
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _exact, _Interval


def _cube(half):
    domain = Box(point([-x for x in half]), point(half))
    return Model((), F(0), domain, '0' * 64)


def _contains(pair, value):
    return F(pair[0]) <= value <= F(pair[1])


def test_unequal_sections_recover_the_long_box_after_translation():
    model = _cube((1, 0.5, 0.25))
    lo, hi = model.domain.lower, model.domain.upper
    left = flux.integrate(model, Box(lo, point((0.25, *hi[1:]))))
    right = flux.integrate(model, Box(point((0.25, *lo[1:])), hi))
    assert left[0].lower > right[0].upper
    row = shape.describe(flux.add(left, right))
    assert row == shape.describe(flux.integrate(model))
    assert all(_contains(a, 0) for a in row['center_nm'])
    for i, d in enumerate((3, 12, 48)):
        assert _contains(row['variance_nm2'][i], F(1, d))
        a, b = map(F, row['spread_nm'][i])
        assert 0 <= a and a * a <= F(1, d) <= b * b
    assert _contains(row['ratio'], 2)
    assert [a['line'] for a in row['axes']] == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]


@pytest.mark.parametrize(
    ('half', 'expected'),
    [
        ((1, 0.25, 0.25), [True, False, False]),
        ((1, 1, 0.25), [False, False, True]),
        ((1, 1, 1), [False] * 3),
    ],
)
def test_no_preferred_direction_in_a_repeated_eigenspace(half, expected):
    row = shape.describe(flux.integrate(_cube(half)))
    assert list(map(bool, row['axes'])) == expected


def _moments(entries):
    return tuple(_exact(i) for i in (1, 0, 0, 0, *entries))


def test_tilted_axis_with_known_angle_and_a_nearly_degenerate_pair():
    # Two equal diagonal entries alone do not imply a repeated eigenvalue.
    row = shape.describe(_moments([2, -1, 0, 2, 0, 0]))
    assert _contains(row['variance_nm2'][0], 3)
    a, b, c = row['axes'][0]['line']
    assert a == -b and c == 0 and a
    assert F(row['axes'][0]['sin_max']) <= F(1, 10**6)
    assert row['ratio'] is not None
    assert shape.describe(_moments([3, 0, 0, 0, 0, 0]))['ratio'] is None
    v = list(_moments([1, 0, 0, 1, 0, F(1, 4)]))
    v[4] = _Interval(F(1) - F(1, 10**15), F(1) + F(2, 10**15))
    assert list(map(bool, shape.describe(tuple(v))['axes'])) == [False, False, True]


def test_reject_vanishing_support_and_impossible_or_unresolved_shapes():
    for v in (_exact(0), _Interval(F(0), F(1))):
        with pytest.raises(ValueError, match='positive'):
            shape.describe((v, *flux.ZERO[1:]))
    with pytest.raises(ArithmeticError, match='negative'):
        shape.describe(_moments([1, 0, 0, 1, 0, -1]))
    with pytest.raises(ArithmeticError, match='width'):
        shape.describe((*_moments([1, 0, 0, 1, 0, 1])[:9], _Interval(F(1), F(2))))


def test_clear_midpoint_alone_does_not_certify_the_centroid():
    from devtools.reference_validator.model import Atom

    box = _cube((1, 1, 1)).domain
    model = Model((Atom(0, point((0, 0, 0)), F(1, 4)),), F(), box, '0' * 64)
    for x, status in [
        (['0', '0'], 'blocked'),
        (['1/4', '3/4'], 'unresolved'),
        (['1/2', '3/4'], 'free'),
        (['2', '2'], 'outside'),
    ]:
        center = [x, ['0', '0'], ['0', '0']]
        assert shape.clearance(model, center) == status
    right = Box(point((0, -1, -1)), box.upper)
    assert (
        shape.clearance(model, [['-1/2', '-1/2'], ['0', '0'], ['0', '0']], [right])
        == 'outside'
    )


def test_unresolved_line_is_not_created_by_rounding_the_report():
    v = _moments([1 + F(1, 2**164), 0, 0, 1, 0, F(1, 2)])
    result = shape.describe(v)
    lo, hi = result['variance_nm2'][:2]
    if F(lo[0]) <= F(hi[1]):
        assert result['axes'][:2] == [None, None]


def test_closed_union_must_cover_the_entire_centroid_enclosure():
    model = _cube((1, 1, 1))
    center = [['-1/2', '1/2'], ['-1/3', '1/3'], ['-1/7', '1/7']]

    def column(x0, x1, y0=-1, y1=1):
        return Box(point((x0, y0, -1)), point((x1, y1, 1)))

    left, right = column(-1, 0), column(0, 1)
    for boxes in (
        [right, left],
        [left, column(0, 1, -1, 0), column(0, 1, 0, 1)],
        [left, left, column(F(-1, 7), 1)],
    ):
        assert shape.clearance(model, center, boxes) == 'free'
    # Even all eight corners and the midpoint can miss a narrow gap.
    for boxes in (
        [left, column(F(1, 2**110), 1)],
        [left, column(0, 1, -1, F(1, 4))],
        [left, column(0, 1, -1, 0), column(0, 1, F(1, 5), 1)],
        [left],
    ):
        assert shape.clearance(model, center, boxes) == 'unresolved'
    assert shape.clearance(model, center, []) == 'outside'
    assert shape.clearance(model, center, [column(F(3, 4), 1)]) == 'outside'
    assert shape.clearance(model, [['0', '0']] * 3, [left]) == 'free'
    assert shape.clearance(model, [*center[:2], ['0', '0']], [left, right]) == 'free'
    assert (
        shape.clearance(model, [*center[:2], ['0', '2']], [left, right]) == 'unresolved'
    )
