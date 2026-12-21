"""Argument contracts for partitioning strict DFND support by planes."""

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


def _sections(value, caller=None):
    from topomt.dfnd._anchor import _coordinates_nm
    from topomt.dfnd.feature_section_partition import _normal as exact_normal

    try:
        rows = []
        for position, normal in value:
            _coordinates_nm(position)
            rows.append((position, exact_normal(normal)))
        if not rows:
            raise ValueError('At least one section is required')
    except (TypeError, ValueError, OverflowError) as exc:
        raise ArgumentError(
            arg_name='sections', value=value, caller=caller, reason=str(exc)
        ) from exc
    return rows


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'position': _position('position'),
    'normal': _normal,
    'include_volumes': _volumes,
    'sections': _sections,
}
