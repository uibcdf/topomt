"""Joint reach bounds for two or three partial sweeps on one pose piece."""

from fractions import Fraction as F
from itertools import combinations

from devtools.benchlab.junction_profiles import _integral
from devtools.benchlab.probe_access_volumes import _clip, _faces_and_volume
from devtools.reference_validator.model import Atom
from devtools.reference_validator.verify._interval import _exact, _Interval
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.polytope import _canonical
from topomt.dfnd.core.probe_regions import dot, sub


def _greater_power(a, b, scale):
    """Return the scaled half-space where power to a is at least power to b."""
    offset = (
        dot(a.center, a.center) - a.radius**2 - dot(b.center, b.center) + b.radius**2
    )
    return _canonical((*[2 * x for x in sub(a.center, b.center)], offset * scale))


def _intersection(cell, scale, balls):
    """Integrate where all powers are nonpositive by partitioning on the maximum."""
    # Coincident centers have a fixed order. Equal powers throughout a
    # 3D region must be integrated just once, even with several owners.
    distinct: dict[tuple[F, F, F], Atom] = {}
    for ball in balls:
        if ball.center not in distinct or ball.radius < distinct[ball.center].radius:
            distinct[ball.center] = ball
    sites = tuple(distinct.values())
    if any(
        _squared(a.center, b.center) >= (a.radius + b.radius) ** 2
        for a, b in combinations(sites, 2)
    ):
        return _exact(0)
    total = F(0)
    inside = _exact(0)
    for site in sites:
        planes = (
            _greater_power(site, other, scale) for other in sites if other is not site
        )
        region = _clip(cell, ((p[:3], p[3]) for p in planes))
        size, outside = _integral(region, scale, site, F(0))
        total += size
        inside += _exact(size) - outside
    if total != _faces_and_volume(cell, scale)[1]:
        raise ArithmeticError('Maximum power cells do not partition the pose piece')
    return inside


def _joint_lower_bounds(cell, scale, ball, total, hits, trials):
    """Prove disjoint classes from intersections of the inner witness balls."""
    if not 2 <= len(trials) <= 3:
        return {}
    # Each variable owner has a known inner ball and an upper bound on
    # its true swept volume. Anything added to an inner intersection
    # must belong to at least one of these marginal remainders.
    inner = {i: Atom(0, w, lo) for i, (w, lo, _) in trials.items()}
    joint: dict[frozenset[str], _Interval] = {frozenset(): total}
    for i in trials:
        joint[frozenset((i,))] = hits[i]
    for n in range(2, len(trials) + 1):
        for members in combinations(trials, n):
            part = _intersection(cell, scale, (ball, *(inner[i] for i in members)))
            gap = sum((hits[i].upper - hits[i].lower for i in members), F(0))
            cap = min(hits[i].upper for i in members)
            joint[frozenset(members)] = _Interval(part.lower, part.upper + gap).clip(
                F(0), cap
            )

    # The remaining owners are either absent or cover the piece within
    # the stated bounds. Charge every possible miss of a full owner.
    fixed = {i for i, v in hits.items() if i not in trials and v.upper}
    lost = sum((total.upper - hits[i].lower for i in fixed), F(0))
    lower = {}
    for group in joint:
        # Inclusion-exclusion gives the volume hit by exactly this group.
        amount = -lost
        for superset, interval in joint.items():
            if group <= superset:
                amount += (
                    -interval.upper
                    if (len(superset) - len(group)) % 2
                    else interval.lower
                )
        if amount > 0:
            lower[tuple(sorted(group | fixed))] = amount
    return lower
