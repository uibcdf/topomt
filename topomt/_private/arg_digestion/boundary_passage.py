"""Argument contracts for passage through a finite strict DFND result."""

from numbers import Integral

from topomt._private.smonitor import ArgumentError

from .digest import arg_digest
from .shore_areas import _Reader


def _passage_arguments(reader: _Reader) -> _Reader:
    """Keep the two endpoint selections independent of molecular selection syntax."""
    return arg_digest(
        digestion_source=__name__, digestion_style='registry', standardizer=None
    )(reader)


def _side(name):
    def digest(value, caller=None):
        if not isinstance(value, (str, bytes)):
            try:
                ids = tuple(value)
            except TypeError:
                ids = None
            if ids is not None and all(
                isinstance(i, Integral) and not isinstance(i, bool) and int(i) >= 0
                for i in ids
            ):
                return tuple(map(int, ids))
        raise ArgumentError(
            arg_name=name,
            value=value,
            caller=caller,
            reason='Expected an iterable of nonnegative integer IDs.',
        )

    return digest


def _by(value, caller=None):
    if isinstance(value, str) and value in ('atom', 'patch'):
        return value
    raise ArgumentError(
        arg_name='by',
        value=value,
        caller=caller,
        reason='Select by source atom or by free hull patch.',
    )


ARGUMENT_DIGESTERS = {'side_a': _side('side_a'), 'side_b': _side('side_b'), 'by': _by}
