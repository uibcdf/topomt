"""Validate route coordinates and exact interval parameters."""

from fractions import Fraction as F
from numbers import Integral, Real

from topomt._private.smonitor import ArgumentError

from .digest import arg_digest
from .probe_access import _backend
from .section_access import _include_boundary
from .shore_areas import _feature, _Reader
from .wall_profile import _text


def _route_access_arguments(reader: _Reader) -> _Reader:
    return arg_digest(
        digestion_source=__name__, digestion_style='registry', standardizer=None
    )(reader)


def _route(value, caller=None):
    from topomt.dfnd.feature_route_clearance import _positions

    try:
        return _positions(value)
    except (TypeError, ValueError) as exc:
        raise ArgumentError(
            arg_name='route', value=value, caller=caller, reason=str(exc)
        ) from exc


def _intervals(value, caller=None):
    if value is None:
        return None
    try:
        rows = set()
        for segment, a, b in value:
            if (
                not isinstance(segment, Integral)
                or isinstance(segment, bool)
                or segment < 0
            ):
                raise ValueError('Segment indices must be nonnegative integers')
            if any(isinstance(x, bool) or not isinstance(x, Real) for x in (a, b)):
                raise ValueError('Interval bounds must be real numbers')
            lo, hi = F(a), F(b)
            if not 0 <= lo < hi <= 1:
                raise ValueError('Each interval must have increasing bounds in [0, 1]')
            rows.add((int(segment), lo, hi))
        if not rows:
            raise ValueError('Provide at least one interval')
        return sorted(rows)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ArgumentError(
            arg_name='intervals', value=value, caller=caller, reason=str(exc)
        ) from exc


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'route': _route,
    'objective': _text('objective'),
    'intervals': _intervals,
    'include_boundary': _include_boundary,
    'backend': _backend,
}
