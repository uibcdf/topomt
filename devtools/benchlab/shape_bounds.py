"""Bound shape on a given free-volume support without assigning tied axes."""

from fractions import Fraction as F
from math import gcd

import numpy as np

from devtools.benchlab.moment_bounds import PAIRS, require_width
from devtools.benchlab.moment_flux import LIMIT
from devtools.reference_validator.model import Box, Model
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import (
    _exact,
    _Interval,
    _outward,
    _sqrt,
)
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import cross, dot

WIDTH = F(1, 10**9)
SIN_LIMIT = F(1, 10**6)


def _mid(v):
    return (v.lower + v.upper) / 2


def _bound(v):
    return max(abs(v.lower), abs(v.upper))


def _pair(v):
    x = _outward(v, 128)
    return [str(x.lower), str(x.upper)]


def _check(vector):
    for value in vector:
        saved = _outward(value, 128)
        if saved.upper - saved.lower > WIDTH:
            raise ArithmeticError('Shape width exceeds budget')


def _primitive(vector):
    pivot = max(vector, key=abs)
    if not pivot:
        raise ArithmeticError('Singular candidate frame')
    divisor = gcd(*vector) * (1 if pivot > 0 else -1)
    return tuple(x // divisor for x in vector)


def _frame(covariance):
    # NumPy supplies candidates only. Rebuild an exactly orthogonal integer
    # frame so that no floating eigensolver residual is implicitly discarded.
    matrix = np.zeros((3, 3))
    for v, (i, j) in zip(covariance, PAIRS, strict=True):
        matrix[i, j] = matrix[j, i] = float(_mid(v))
    _, basis = np.linalg.eigh(matrix)
    a, b = [tuple(round(float(x) * 2**52) for x in basis[:, i]) for i in (2, 1)]
    a = _primitive(a)
    c = _primitive(cross(a, b))
    return (a, _primitive(cross(c, a)), c)


def _project(covariance, a, b):
    value = _exact(0)
    for entry, (i, j) in zip(covariance, PAIRS, strict=True):
        coeff = a[i] * b[j] + (a[j] * b[i] if i != j else 0)
        value += entry * _exact(coeff)
    return value / _sqrt(F(dot(a, a) * dot(b, b)), 192)


def _spectrum(covariance):
    axes = _frame(covariance)
    rows = [[_project(covariance, a, b) for b in axes] for a in axes]
    centers = [_mid(row[i]) for i, row in enumerate(rows)]
    radii = [
        sum(
            _bound(v - _exact(centers[i])) if j == i else _bound(v)
            for j, v in enumerate(row)
        )
        for i, row in enumerate(rows)
    ]
    # The maximum absolute row sum bounds the symmetric perturbation
    # from the diagonal approximation, including its off-diagonal terms.
    error = max(radii)
    order = sorted(range(3), key=centers.__getitem__, reverse=True)
    intervals = [_Interval(x - error, x + error) for x in centers]
    if any(v.upper < 0 for v in intervals):
        raise ArithmeticError('A covariance eigenvalue is strictly negative')
    values = [_outward(intervals[i].clip(F(), intervals[i].upper), 128) for i in order]
    spreads = [
        _Interval(_sqrt(v.lower, 160).lower, _sqrt(v.upper, 160).upper) for v in values
    ]
    _check(values)
    _check(spreads)
    directions: list[dict | None] = []
    for pos, i in enumerate(order):
        gap = min(abs(centers[i] - centers[j]) for j in order if i != j)
        # Expanding the candidate in the true eigenbasis bounds sin(angle)
        # by its residual divided by the distance to all other eigenvalues.
        overlap = any(
            max(values[pos].lower, v.lower) <= min(values[pos].upper, v.upper)
            for j, v in enumerate(values)
            if j != pos
        )
        if overlap or gap <= 2 * error:
            directions.append(None)
        else:
            sine = _outward(_exact(radii[i] / (gap - error)), 128).upper
            directions.append(
                dict(line=list(axes[i]), sin_max=str(sine))
                if sine <= SIN_LIMIT
                else None
            )
    return values, spreads, directions


@attributed('numpy', route='benchlab', retain=False)
def describe(raw: tuple) -> dict:
    """Normalize the ten additive moments about the original Cartesian origin.

    Return outward rational intervals for the centroid, packed covariance,
    variances, spreads and possible elongation, plus checked unoriented lines.
    Each line uses integer coordinates with arbitrary normalization.
    """
    v = raw[0]
    if v.lower <= 0:
        raise ValueError('Shape requires a strictly positive volume')
    require_width(raw, LIMIT)
    mu = [m / v for m in raw[1:4]]
    cov = [
        q / v - (mu[i].square() if i == j else mu[i] * mu[j])
        for q, (i, j) in zip(raw[4:], PAIRS, strict=True)
    ]
    _check(mu)
    _check(cov)
    values, spreads, axes = _spectrum(cov)
    return dict(
        center_nm=list(map(_pair, mu)),
        covariance_nm2=list(map(_pair, cov)),
        variance_nm2=list(map(_pair, values)),
        spread_nm=list(map(_pair, spreads)),
        ratio=_pair(spreads[0] / spreads[1]) if spreads[1].lower > 0 else None,
        axes=axes,
    )


def _covered(xyz: list[_Interval], boxes: list[Box], axis: int = 0) -> bool:
    """Cover a closed enclosure by exact slabs, retaining degenerate axes."""
    if not boxes:
        return False
    if axis == len(xyz):
        return True
    lo, hi = xyz[axis].lower, xyz[axis].upper
    # Within each open slab the active boxes are constant. As boxes are
    # closed, the same boxes cover both endpoints. A point needs its own test.
    cuts = sorted(
        {x for box in boxes for x in (box.lower[axis], box.upper[axis]) if lo < x < hi}
    )
    for a, b in zip([lo, *cuts], [*cuts, hi], strict=True):
        active = [box for box in boxes if box.lower[axis] <= a and b <= box.upper[axis]]
        if not _covered(xyz, active, axis + 1):
            return False
    return True


def clearance(model: Model, center_nm: list, boxes: list[Box] | None = None) -> str:
    """Test a full centroid enclosure against a hull, optional boxes and every ball.

    A free answer still requires component location for a particular
    disconnected support. A point on an obstacle has zero clearance.
    """
    xyz = [_Interval(*map(F, pair)) for pair in center_nm]
    inside = True
    for *normal, rhs in domain_planes(model):
        delta = sum(
            (_exact(n) * x for n, x in zip(normal, xyz, strict=True)), _exact(-rhs)
        )
        if delta.lower > 0:
            return 'outside'
        inside &= delta.upper <= 0
    if boxes is not None:

        def overlaps(box):
            return all(
                x.lower <= hi and x.upper >= lo
                for x, lo, hi in zip(xyz, box.lower, box.upper, strict=True)
            )

        candidates = [box for box in boxes if overlaps(box)]
        if not candidates:
            return 'outside'
        inside &= _covered(xyz, candidates)
    for a in model.atoms:
        r2 = (a.radius + model.probe) ** 2
        d2 = sum(
            ((x - _exact(c)).square() for x, c in zip(xyz, a.center, strict=True)),
            _exact(0),
        )
        if d2.upper <= r2:
            return 'blocked'
        inside &= d2.lower > r2
    return 'free' if inside else 'unresolved'
