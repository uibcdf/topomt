"""Outward bounds for body coverage in the target dimension."""

from fractions import Fraction as F

from topomt import pyunitwizard as puw

from .feature_volume import _outward


def _sum_bounds(rows):
    """Add disjoint areas or volumes before rounding the endpoints outwards."""
    lo = hi = F(0)
    for a, b in rows:
        lo += a
        hi += b
    return lo, hi


def _measurement(bounds, scale, width, *, dimension=2):
    unit = f'nm**{dimension}'
    name = 'area' if dimension == 2 else 'volume'
    lo, hi = _outward(*(v / scale**dimension for v in bounds))
    estimate = None
    if lo == hi:
        status = 'exact'
        estimate = lo
    elif width is not None and F(hi) - F(lo) > width:
        status = 'unresolved'
    else:
        status = 'bounded'
        if width is not None and lo > 0:
            estimate = lo + (hi - lo) / 2
    return {
        'status': status,
        'interval': (puw.quantity(lo, unit), puw.quantity(hi, unit)),
        name: puw.quantity(estimate, unit) if estimate is not None else None,
    }
