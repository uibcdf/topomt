"""Public argument contracts for fixed-position probe access."""

from numbers import Real

import numpy as np

from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError

from .digest import arg_digest
from .shore_areas import _Reader


def _access_arguments(reader: _Reader) -> _Reader:
    """Preserve the received lengths, including exact rational positions."""
    return arg_digest(
        digestion_source=__name__, digestion_style='registry', standardizer=None
    )(reader)


def _position(name):
    def digest(value, caller=None):
        from topomt.dfnd._anchor import _coordinates_nm

        try:
            _coordinates_nm(value)
        except (ValueError, TypeError, OverflowError) as exc:
            raise ArgumentError(
                arg_name=name, value=value, caller=caller, reason=str(exc)
            ) from exc
        return value

    return digest


def _radii(value, caller=None):
    if value is None:
        return None
    if puw.is_quantity(value) and puw.check(value, dimensionality={'[L]': 1}):
        raw = np.asarray(puw.get_value(value))
        if (
            raw.ndim == 1
            and raw.size
            and all(
                isinstance(x, Real) and not isinstance(x, bool) for x in raw.tolist()
            )
        ):
            try:
                nm = np.asarray(puw.get_value(value, to_unit='nm'), dtype=float)
                if np.isfinite(nm).all() and nm.min() >= 0 and len(set(nm)) == nm.size:
                    return value
            except (ValueError, TypeError, OverflowError):
                pass
    raise ArgumentError(
        arg_name='probe_radii',
        value=value,
        caller=caller,
        reason='Expected a length vector of distinct finite nonnegative radii.',
    )


def _backend(value, caller=None):
    if isinstance(value, str) and value in ('auto', 'python', 'rust'):
        return value
    raise ArgumentError(
        arg_name='backend',
        value=value,
        caller=caller,
        reason='Expected auto, python or rust.',
    )


ARGUMENT_DIGESTERS = {
    'position': _position('position'),
    'probe_radii': _radii,
    'backend': _backend,
}
