"""Joint reach bounds for two or three partial sweeps on one pose piece."""

from fractions import Fraction as F
from itertools import combinations

from devtools.benchlab.junction_profiles import _integral
from devtools.benchlab.probe_access_volumes import _clip, _faces_and_volume
from devtools.reference_validator.model import Atom
from devtools.reference_validator.verify._interval import _exact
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
