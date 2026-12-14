"""Verify an endpoint-limited route using only the uniform physical model."""

from dataclasses import replace
from fractions import Fraction as F
from math import inf, nextafter

from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify._interval import _exact, _sqrt
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
    segment_is_free,
)


def _nonnegative(first, last, length2):
    # The quadratic on [0,1] is length2*t² + slope*t + first.
    # Test the two ends, then the discriminant for an interior minimum.
    if min(first, last) < 0:
        raise ValueError('The proposed endpoint bound fails at a vertex')
    slope = last - first - length2
    if -2 * length2 < slope < 0 and slope**2 > 4 * length2 * first:
        raise ValueError('A segment interior violates the proposed bound')


def check(model: Model, path: list[tuple], endpoints: tuple, atom_id: int) -> dict:
    """Prove a supremal strict probe radius for fixed endpoints in nm.

    The first endpoint and one atom give a universal upper bound.
    Certify the entire path against the squared center distance there
    without sampling, projection or a DFN. Also replay both neighboring
    binary64 probes with the independent collision predicates.
    """
    path = list(map(point, path))
    if len(path) < 2 or (path[0], path[-1]) != endpoints or path[0] == path[-1]:
        raise ValueError('Require the same two distinct endpoints')
    if not all(contains(model.domain, p) for p in path):
        raise ValueError('Path leaves the convex hull')
    if len({a.radius for a in model.atoms}) != 1:
        raise ValueError('Proof requires uniform atomic radii')
    (atom,) = [a for a in model.atoms if a.source_id == atom_id]
    d2 = _squared(path[0], atom.center)
    if d2 <= (atom.radius + model.probe) ** 2:
        raise ValueError('Probe does not fit at the proposed endpoint')
    lengths = [_squared(p, q) for p, q in zip(path, path[1:])]
    if not all(lengths):
        raise ValueError('Repeated path position')
    for site in model.atoms:
        values = [_squared(p, site.center) - d2 for p in path]
        for a, b, length2 in zip(values[:-1], values[1:], lengths, strict=True):
            _nonnegative(a, b, length2)

    radius = _sqrt(d2, 192) - _exact(atom.radius)
    x = float(radius.lower)
    if (F(x) + atom.radius) ** 2 < d2:
        y = nextafter(x, inf)
    else:
        x, y = nextafter(x, -inf), x
    lower, upper = F(x), F(y)
    if not (lower + atom.radius) ** 2 < d2 <= (upper + atom.radius) ** 2:
        raise ArithmeticError('Could not isolate adjacent binary64 probes')
    small, large = replace(model, probe=lower), replace(model, probe=upper)
    if point_is_free(large, path[0]) or not all(
        segment_is_free(small, p, q) for p, q in zip(path, path[1:])
    ):
        raise ArithmeticError('Neighboring probe decisions disagree')
    return dict(
        atom_id=atom_id,
        center_distance_nm2=str(d2),
        atom_radius_nm=str(atom.radius),
        segments=len(lengths),
        atom_checks=len(lengths) * len(model.atoms),
        bound_nm=[str(radius.lower), str(radius.upper)],
        last_clear_nm=str(lower),
        first_excluded_nm=str(upper),
        clear_model_sha256=small.digest,
        excluded_model_sha256=large.digest,
    )
