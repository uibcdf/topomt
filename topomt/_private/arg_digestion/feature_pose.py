"""Admit one explicitly aligned finite participant pose."""

from collections.abc import Mapping
from numbers import Integral, Real

import numpy as np

from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError

from .boundary_passage import _side
from .digest import arg_digest
from .dry_sweep import _features
from .shore_areas import _feature, _integer, _Reader
from .wall_profile import _text


def _pose_arguments(reader: _Reader) -> _Reader:
    return arg_digest(
        digestion_source=__name__, digestion_style='registry', standardizer=None
    )(reader)


def _length(name, rank):
    def digest(value, caller=None):
        if puw.is_quantity(value) and puw.check(value, dimensionality={'[L]': 1}):
            arr = np.asarray(puw.get_value(value, to_unit='nm'))
            if (
                arr.ndim == rank
                and arr.size
                and arr.dtype.kind in 'iuf'
                and (rank != 2 or arr.shape[1] == 3)
                and (rank != 1 or np.all(arr > 0))
                and (rank != 0 or arr >= 0)
            ):
                nm = arr.astype(float, copy=True)
                if np.isfinite(nm).all() and (rank != 1 or np.all(nm > 0)):
                    return puw.quantity(nm if rank else nm.item(), 'nm')
        raise ArgumentError(
            arg_name=name,
            value=value,
            caller=caller,
            reason='Use finite lengths for one (N, 3) frame, positive radii and a nonnegative scalar cutoff.',
        )

    return digest


def _ids(name, value, caller):
    axes = _side(name)(value, caller=caller)
    if axes and len(set(axes)) == len(axes):
        return axes
    raise ArgumentError(
        arg_name=name,
        value=value,
        caller=caller,
        reason='Use distinct nonnegative indices.',
    )


def _atom_indices(value, caller=None):
    return None if value is None else _ids('pose_atom_indices', value, caller)


def _participants(value, caller=None):
    if value is None:
        return None
    if isinstance(value, Mapping) and value:
        return {
            _text('participants')(k, caller=caller): _ids('participants', v, caller)
            for k, v in value.items()
        }
    raise ArgumentError(
        arg_name='participants',
        value=value,
        caller=caller,
        reason='Name each group of pose atoms.',
    )


def _correspondence(value, caller=None):
    if value is None:
        return {}
    if (
        isinstance(value, Mapping)
        and all(
            isinstance(x, Integral) and not isinstance(x, bool) and int(x) >= 0
            for pair in value.items()
            for x in pair
        )
        and len(set(value.values())) == len(value)
    ):
        return {int(i): int(j) for i, j in value.items()}
    raise ArgumentError(
        arg_name='reference_atom_map',
        value=value,
        caller=caller,
        reason='Map pose atom indices to distinct reference atom indices.',
    )


def _option(name, choices):
    def digest(value, caller=None):
        if type(value) is type(choices[0]) and value in choices:
            return value
        raise ArgumentError(
            arg_name=name,
            value=value,
            caller=caller,
            reason=f'Expected one of {choices}.',
        )

    return digest


def _window(value, caller=None):
    if value is None:
        return None
    window = _length('window', 2)(value, caller=caller)
    corners = puw.get_value(window, to_unit='nm')
    if corners.shape == (2, 3) and np.all(corners[0] < corners[1]):
        return window
    raise ArgumentError(
        arg_name='window',
        value=value,
        caller=caller,
        reason='Supply lower and upper corners in increasing order on all three axes.',
    )


def _fraction(value, caller=None):
    if (
        not isinstance(value, Real)
        or isinstance(value, bool)
        or value < 0
        or not value <= 1
    ):
        raise ArgumentError(
            arg_name='max_unresolved_fraction',
            value=value,
            caller=caller,
            reason='Use a fraction of the whole pose between 0 and 1.',
        )
    return float(value)


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'feature_ids': _features,
    'window': _window,
    'max_unresolved_fraction': _fraction,
    'source_depth': _integer('source_depth', 6),
    'pose_id': _text('pose_id'),
    'pose_coordinates': _length('pose_coordinates', 2),
    'pose_radii': _length('pose_radii', 1),
    'cutoff': _length('cutoff', 0),
    'pose_atom_indices': _atom_indices,
    'pose_structure_index': _integer('pose_structure_index', optional=True),
    'participants': _participants,
    'reference_atom_map': _correspondence,
    'include_occupancy': _option('include_occupancy', (False, True)),
    'allow_shared_carriers': _option('allow_shared_carriers', (False, True)),
    'pbc': _option('pbc', (False,)),
    'alignment': _option('alignment', ('identity',)),
}
