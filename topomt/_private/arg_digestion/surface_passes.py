"""Argument contracts for a designated wall and its optional exclusion layer."""

from fractions import Fraction
from numbers import Real

import numpy as np

from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError

from .boundary_passage import _side
from .digest import arg_digest
from .probe_access import _backend
from .shore_areas import _feature, _Reader


def _surface_arguments(reader: _Reader) -> _Reader:
    return arg_digest(
        digestion_source=__name__, digestion_style='registry', standardizer=None
    )(reader)


def _wall_atoms(value, caller=None):
    ids = _side('wall_atom_indices')(value, caller=caller)
    if ids and len(set(ids)) == len(ids):
        return tuple(sorted(ids))
    raise ArgumentError(
        arg_name='wall_atom_indices',
        value=ids,
        caller=caller,
        reason='Provide a nonempty set of distinct source atom indices.',
    )


def _thickness(value, caller=None):
    if value is None:
        return Fraction(0)
    if puw.is_quantity(value) and puw.check(value, dimensionality={'[L]': 1}):
        array = np.asarray(puw.get_value(value, to_unit='nm'))
        raw = array.item() if array.ndim == 0 else None
        if isinstance(raw, Real) and not isinstance(raw, bool):
            try:
                thickness = Fraction(raw)
                if thickness >= 0:
                    return thickness
            except (TypeError, ValueError, OverflowError):
                pass
    raise ArgumentError(
        arg_name='layer_thickness',
        value=value,
        caller=caller,
        reason='Provide a finite nonnegative scalar with length units.',
    )


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'wall_atom_indices': _wall_atoms,
    'layer_thickness': _thickness,
    'backend': _backend,
}
