"""Locate changes of the nearest atomic surface on one free segment."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, groupby, pairwise
from typing import NamedTuple

from topomt.dfnd.core.separator_events import _interval, _surd_key, _surd_sign


class _UnresolvedEvents(ArithmeticError):
    """The intervals of distinct algebraic events cannot be separated."""


class _Line(NamedTuple):
    # Squared center distance is L² t² + m t + b.
    m: F
    b: F
    radius: F
    ids: tuple[int, ...]


def _uniform(length2, sites):
    """Sweep the lower envelope after cancelling the common quadratic term."""
    ordered = sorted(sites, key=lambda s: (s.parameter, s.perpendicular2, s.source_id))
    stack: list[tuple[F, _Line]] = []
    for d, group in groupby(ordered, key=lambda s: s.parameter):
        first, *rest = group
        ids = (
            first.source_id,
            *(s.source_id for s in rest if s.perpendicular2 == first.perpendicular2),
        )
        line = _Line(
            -2 * length2 * d, first.perpendicular2 + length2 * d**2, first.radius, ids
        )
        while stack:
            entry, prev = stack[-1]
            start = (line.b - prev.b) / (prev.m - line.m)
            # Equality retains an atom that limits just the crossing point.
            if start >= entry:
                break
            stack.pop()
        else:
            start = F(0)
        if start <= 1:
            stack.append((start, line))
    for i, (start, line) in enumerate(stack):
        end = stack[i + 1][0] if i + 1 < len(stack) else F(1)
        yield start, end, line


def _rational(t):
    return t, 0, F(0)


def _side(key, t):
    base, sign, square = key
    return _surd_sign(base - t, sign, square)


def _difference(length2, p, q):
    """Compare larger-radius p to q via A and A² - 4 delta² Dq."""
    delta2 = (p.radius - q.radius) ** 2
    m, b = p.m - q.m, p.b - q.b - delta2
    return (
        m,
        b,
        m * m - 4 * delta2 * length2,
        2 * m * b - 4 * delta2 * q.m,
        b * b - 4 * delta2 * q.b,
    )


def _order(length2, p, q, key):
    """Sign of clearance(p) - clearance(q) at a rational or quadratic event."""
    if p.radius < q.radius:
        return -_order(length2, q, p, key)
    u, sign, square = key
    m, b, a2, a1, a0 = _difference(length2, p, q)
    branch = _surd_sign(m * u + b, m * sign, square)
    if p.radius == q.radius or branch < 0:
        return branch
    return _surd_sign(
        a2 * (u * u + square) + a1 * u + a0,
        sign * (2 * a2 * u + a1),
        square,
    )


def _roots(a, b, c):
    if a:
        disc = b * b - 4 * a * c
        if disc >= 0:
            for sign in (-1, 1):
                yield _surd_key(-b / (2 * a), sign / (2 * a), disc)
    elif b:
        yield _rational(-c / b)
    # Identical curves have no isolated exchange. Compare them on the interval.


def _winners(length2, active, key):
    best = active[0]
    tied = [best]
    for other in active[1:]:
        order = _order(length2, other, best, key)
        if order < 0:
            best = other
            tied = [best]
        elif order == 0:
            tied.append(other)
    return tied


def _owners(length2, active, key):
    return tuple(sorted(i for line in _winners(length2, active, key) for i in line.ids))


def _crossings(length2, p, q, start, end):
    if p.radius < q.radius:
        p, q = q, p
    m, b, *coefficients = _difference(length2, p, q)
    for key in _roots(*coefficients):
        u, sign, square = key
        if (
            _side(key, start) > 0
            and _side(key, end) < 0
            and _surd_sign(m * u + b, m * sign, square) >= 0
        ):
            yield key


def _contenders(length2, active, start, end, cuts):
    """Discard a curve only if a fixed competitor beats it on the open interval."""
    winners = _winners(length2, active, _rational((start + end) / 2))
    reference = winners[0]
    tied = set(winners)
    remaining = [reference]
    for line in active:
        if line is reference:
            continue
        crossings = tuple(_crossings(length2, reference, line, start, end))
        # A losing curve can become relevant only through equality.
        # Keep tangencies and coincident laws. Endpoints are checked
        # independently against all classes in _pieces.
        if crossings or line in tied:
            cuts.update(crossings)
            remaining.append(line)
    return remaining


def _between(length2, active, start, end):
    # Each radius contributes exactly one curve inside this rational interval.
    cuts = {_rational(start), _rational(end)}
    candidates = remaining = active
    if len(active) > 3:
        candidates = _contenders(length2, active, start, end, cuts)
        # The screen has checked all pairs involving its winner.
        remaining = candidates[1:]
    for p, q in combinations(remaining, 2):
        cuts.update(_crossings(length2, p, q, start, end))
    for left, right in pairwise(sorted(cuts, key=_interval)):
        lo, hi = _interval(left)[1], _interval(right)[0]
        if lo >= hi:
            raise _UnresolvedEvents('Distinct route events lack a separating interval')
        yield left, right, _owners(length2, candidates, _rational((lo + hi) / 2))
        if right != _rational(end):
            yield right, right, _owners(length2, candidates, right)


def _pieces(length2, groups):
    starts, stops = defaultdict(list), defaultdict(list)
    for group in groups.values():
        for lo, hi, line in _uniform(length2, group):
            starts[lo].append(line)
            stops[hi].append(line)
    active: set[_Line] = set()
    previous = F(0)
    for t in sorted(starts.keys() | stops.keys()):
        if t > previous:
            yield from _between(length2, sorted(active), previous, t)
        active.update(starts[t])
        key = _rational(t)
        yield key, key, _owners(length2, sorted(active), key)
        active.difference_update(stops[t])
        previous = t


def _envelope(length2, sites):
    """Keep only actual changes of owner, including isolated ties."""
    groups = defaultdict(list)
    for site in sites:
        groups[site.radius].append(site)
    if len(groups) == 1:
        for lo, hi, line in _uniform(length2, sites):
            yield _rational(lo), _rational(hi), line.ids
        return
    pieces = _pieces(length2, groups)
    start, end, owners = next(pieces)
    for lo, hi, ids in pieces:
        if ids != owners:
            yield start, end, owners
            start, owners = lo, ids
        end = hi
    yield start, end, owners
