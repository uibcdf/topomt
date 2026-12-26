"""Check caller-supplied categorical annotations before reducing a wall."""

from collections.abc import Mapping
from numbers import Integral

from topomt._private.smonitor import ArgumentError

from .boundary_passage import _side
from .digest import arg_digest
from .shore_areas import _feature, _Reader


def _composition_arguments(reader: _Reader) -> _Reader:
    return arg_digest(
        digestion_source=__name__, digestion_style='registry', standardizer=None
    )(reader)


def _text(name, *, optional=False):
    def digest(value, caller=None):
        if optional and value is None:
            return None
        if isinstance(value, str) and value.strip():
            return str(value)
        raise ArgumentError(
            arg_name=name, value=value, caller=caller, reason='Supply a nonempty name.'
        )

    return digest


def _labels(value, caller=None):
    if isinstance(value, Mapping):
        labels = {}
        for i, name in value.items():
            if (
                isinstance(i, bool)
                or not isinstance(i, Integral)
                or i < 0
                or (name is not None and not (isinstance(name, str) and name.strip()))
            ):
                break
            labels[int(i)] = None if name is None else str(name)
        else:
            return labels
    raise ArgumentError(
        arg_name='atom_labels',
        value=value,
        caller=caller,
        reason='Map nonnegative source atom indices to nonempty strings or None.',
    )


def _wall_subset(value, caller=None):
    if value is None:
        return None
    indices = _side('wall_atom_indices')(value, caller=caller)
    if len(indices) != len(set(indices)):
        raise ArgumentError(
            arg_name='wall_atom_indices',
            value=indices,
            caller=caller,
            reason='Give each source atom at most once.',
        )
    return tuple(sorted(indices))


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'wall_atom_indices': _wall_subset,
    'atom_labels': _labels,
    'label_source': _text('label_source'),
    'source_id': _text('source_id', optional=True),
}
