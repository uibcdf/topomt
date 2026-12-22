"""Argument contracts for finite passage in parallel probe-center layers."""

from collections.abc import Mapping
from numbers import Integral

from topomt._private.smonitor import ArgumentError

from .digest import arg_digest
from .probe_access import _backend
from .section_partition import _normal
from .shore_areas import _feature, _Reader


def _layer_passage_arguments(reader: _Reader) -> _Reader:
    return arg_digest(
        digestion_source=__name__, digestion_style='registry', standardizer=None
    )(reader)


def _layers(value, caller=None):
    from topomt.dfnd._anchor import _coordinates_nm

    try:
        layers = [tuple(map(_coordinates_nm, layer)) for layer in value]
        if not layers or any(len(layer) < 2 for layer in layers):
            raise ValueError('Provide at least one layer with two or more anchors')
    except (TypeError, ValueError) as exc:
        raise ArgumentError(
            arg_name='layers', value=value, caller=caller, reason=str(exc)
        ) from exc
    return layers


def _lower_plane(value, caller=None):
    from topomt.dfnd._anchor import _coordinates_nm

    if value is None:
        return None
    try:
        return _coordinates_nm(value)
    except (TypeError, ValueError) as exc:
        raise ArgumentError(
            arg_name='lower_plane', value=value, caller=caller, reason=str(exc)
        ) from exc


def _separators(value, caller=None):
    from topomt.dfnd._anchor import _coordinates_nm
    from topomt.dfnd.feature_section_partition import _normal as exact_normal

    if value is None:
        return {}
    try:
        if not isinstance(value, Mapping) or any(
            not isinstance(name, str) or not name.strip() for name in value
        ):
            raise ValueError('Provide a mapping of names to separator planes')
        return {
            name: (_coordinates_nm(point), exact_normal(normal))
            for name, (point, normal) in value.items()
        }
    except (TypeError, ValueError) as exc:
        raise ArgumentError(
            arg_name='separators', value=value, caller=caller, reason=str(exc)
        ) from exc


def _max_triplets(value, caller=None):
    if isinstance(value, Integral) and not isinstance(value, bool) and value > 0:
        return int(value)
    raise ArgumentError(
        arg_name='max_triplets',
        value=value,
        caller=caller,
        reason='Expected a positive integer.',
    )


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'normal': _normal,
    'layers': _layers,
    'lower_plane': _lower_plane,
    'separators': _separators,
    'max_triplets': _max_triplets,
    'backend': _backend,
}
