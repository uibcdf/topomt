"""Argument contracts for strict transverse exit observations."""

from topomt._private.smonitor import ArgumentError

from .boundary_passage import _side
from .digest import arg_digest
from .probe_access import _backend
from .section_partition import _sections
from .shore_areas import _feature, _Reader


def _section_exit_arguments(reader: _Reader) -> _Reader:
    return arg_digest(
        digestion_source=__name__, digestion_style='registry', standardizer=None
    )(reader)


def _terminal_sides(value, caller=None):
    if value is None:
        return None
    try:
        left, right = (_side('terminal_sides')(row, caller=caller) for row in value)
        if left and right and set(left).isdisjoint(right):
            return tuple(sorted(set(left))), tuple(sorted(set(right)))
    except (TypeError, ValueError):
        pass
    raise ArgumentError(
        arg_name='terminal_sides',
        value=value,
        caller=caller,
        reason='Provide two disjoint nonempty groups of free hull patch IDs.',
    )


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'sections': _sections,
    'terminal_sides': _terminal_sides,
    'backend': _backend,
}
