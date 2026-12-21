"""Arguments for connected access on a plane or in a parallel-sided slab."""

from topomt._private.smonitor import ArgumentError

from .digest import arg_digest
from .probe_access import _backend, _position
from .section_partition import _normal
from .shore_areas import _feature, _Reader


def _section_access_arguments(reader: _Reader) -> _Reader:
    return arg_digest(
        digestion_source=__name__, digestion_style='registry', standardizer=None
    )(reader)


def _slab_limits(value, caller=None):
    from topomt.dfnd._anchor import _coordinates_nm

    if value is None:
        return None
    try:
        a, b = value
        return _coordinates_nm(a), _coordinates_nm(b)
    except (TypeError, ValueError) as exc:
        raise ArgumentError(
            arg_name='slab_limits',
            value=value,
            caller=caller,
            reason='Provide two Cartesian positions with length units.',
        ) from exc


def _include_boundary(value, caller=None):
    if type(value) is bool:
        return value
    raise ArgumentError(
        arg_name='include_boundary',
        value=value,
        caller=caller,
        reason='Expected a boolean.',
    )


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'position': _position('position'),
    'normal': _normal,
    'slab_limits': _slab_limits,
    'include_boundary': _include_boundary,
    'backend': _backend,
}
