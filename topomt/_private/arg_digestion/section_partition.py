"""Argument contracts for partitioning one physical DFND section."""

from topomt._private.smonitor import ArgumentError

from .digest import arg_digest
from .probe_access import _position
from .shore_areas import _feature, _Reader


def _section_arguments(reader: _Reader) -> _Reader:
    """Preserve the plane orientation and the exact received position."""
    return arg_digest(
        digestion_source=__name__, digestion_style='registry', standardizer=None
    )(reader)


def _normal(value, caller=None):
    from topomt.dfnd.feature_section_partition import _normal as exact_normal

    try:
        return exact_normal(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ArgumentError(
            arg_name='normal', value=value, caller=caller, reason=str(exc)
        ) from exc


def _volumes(value, caller=None):
    if type(value) is bool:
        return value
    raise ArgumentError(
        arg_name='include_volumes',
        value=value,
        caller=caller,
        reason='Expected a boolean.',
    )


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'position': _position('position'),
    'normal': _normal,
    'include_volumes': _volumes,
}
