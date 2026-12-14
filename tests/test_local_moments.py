"""Check signed moments against independent geometric controls in nm."""

from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import moment_bounds as bounds
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify._interval import _exact, _pi

BOX = Box(point((-1, -0.75, -0.5)), point((1, 0.75, 0.5)))
CENTER = point((0.375, -0.25, 0.125))
SPHERE = Model(
    (Atom(0, CENTER, F(1, 8)),),
    F(1, 8),
    BOX,
    sha256(b'box with offset sphere').hexdigest(),
)
FREE = replace(SPHERE, atoms=())
COVERED = replace(SPHERE, probe=F(3))
THIN = Box(BOX.lower, point((-1 + F(1, 2**40), 0.75, 0.5)))
ORIGIN = point((0, 0, 0))


def analytic(lo=F(-1), hi=F(1), *, sphere=True):
    area = F(3, 2)
    volume = area * (hi - lo)
    first = area * (hi**2 - lo**2) / 2
    second = area * (hi**3 - lo**3) / 3
    terms = list(
        map(
            _exact,
            [volume, first, 0, 0, second, 0, 0, volume * F(3, 16), 0, volume / 12],
        )
    )
    if not sphere:
        return terms
    # Analytic removed ball or hemisphere, about the box origin.
    s = F(1, 4)
    x, y, z = CENTER
    direction = int(lo == x) - int(hi == x)
    v = _pi(90) * _exact(4 * s**3 / (6 if direction else 3))
    axial = _pi(90) * _exact(direction * s**4 / 4)
    q = s**2 / 5
    ball = [
        v * _exact(t)
        for t in (1, x, y, z, x * x + q, x * y, x * z, y * y + q, y * z, z * z + q)
    ]
    for i, scale in ((1, 1), (4, 2 * x), (5, y), (6, z)):
        ball[i] += axial * _exact(scale)
    return [a - b for a, b in zip(terms, ball, strict=True)]


def encloses(got, expected):
    for i, (bound, target) in enumerate(zip(got, expected, strict=True)):
        assert bound.lower <= target.lower <= target.upper <= bound.upper, i


def test_independent_exact_cells_and_thin_cut():
    encloses(bounds.subdivide(FREE, depth=0).values, analytic(sphere=False))
    assert bounds.subdivide(COVERED, depth=0).values == (_exact(0),) * 10
    thin = bounds.subdivide(FREE, THIN, depth=0).values
    encloses(thin, analytic(hi=THIN.upper[0], sphere=False))
    assert thin[0].lower > 0 and thin[1].upper < 0


def test_unresolved_cell_bounds_are_signed_and_budget_is_enforced():
    result = bounds.subdivide(SPHERE, depth=0)
    assert result.uncertain == result.visited == 1
    encloses(result.values, analytic())
    for i in (1, 2, 3, 5, 6, 8):
        assert result.values[i].lower < 0 < result.values[i].upper
    with pytest.raises(ArithmeticError, match='width'):
        bounds.require_width(result.values, F(1, 100))
    with pytest.raises(ValueError, match='depth'):
        bounds.subdivide(SPHERE, depth=11)
    early = bounds.subdivide(SPHERE, depth=8, max_cells=9)
    assert early.visited <= 9 and early.truncated
    encloses(early.values, analytic())


def test_offset_sphere_subdivision_contains_all_ten_analytic_integrals():
    result = bounds.subdivide(SPHERE, depth=8)
    encloses(result.values, analytic())
    bounds.require_width(result.values, F(1, 100))
    for i in (1, 3, 6):
        assert result.values[i].upper < 0
    for i in (2, 5, 8):
        assert result.values[i].lower > 0
