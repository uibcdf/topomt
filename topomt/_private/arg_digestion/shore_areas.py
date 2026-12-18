"""Argument contracts for DFND shore measurements."""

from collections.abc import Callable
from math import isfinite
from typing import TypeVar

import numpy as np

from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError

from .digest import arg_digest

_Reader = TypeVar('_Reader', bound=Callable)


def _shore_arguments(reader: _Reader) -> _Reader:
    """Apply the shore registry while retaining the reader's public signature."""
    return arg_digest(
        digestion_source=__name__,
        digestion_style='registry',
        standardizer=None,
    )(reader)


def _integer(name, maximum=None, *, optional=False):
    def digest(value, caller=None):
        if optional and value is None:
            return None
        if type(value) is int and value >= 0 and (maximum is None or value <= maximum):
            return value
        reason = 'Expected a nonnegative integer.'
        if maximum is not None:
            reason = f'Expected an integer from 0 through {maximum}.'
        raise ArgumentError(arg_name=name, value=value, caller=caller, reason=reason)

    return digest


def _feature(value, caller=None):
    if isinstance(value, str):
        return value
    raise ArgumentError(
        arg_name='feature_id',
        value=value,
        caller=caller,
        reason='Expected a feature ID string.',
    )


def _width_in(unit, dimension):
    def digest(value, caller=None):
        if value is None:
            return None
        if puw.is_quantity(value):
            try:
                raw = np.asarray(puw.get_value(value, to_unit=unit))
                if (
                    raw.ndim == 0
                    and raw.dtype.kind in 'iuf'
                    and isfinite(float(raw))
                    and raw >= 0
                ):
                    return puw.quantity(float(raw), unit)
            except (TypeError, ValueError, OverflowError):
                pass
        raise ArgumentError(
            arg_name='max_width',
            value=value,
            caller=caller,
            reason=f'Expected a finite nonnegative scalar with {dimension} units.',
        )

    return digest


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'piece_id': _integer('piece_id'),
    'depth': _integer('depth', 18),
    'refine_depth': _integer('refine_depth', 18, optional=True),
    'source_depth': _integer('source_depth', 6),
    'max_width': _width_in('nm**2', 'area'),
}
