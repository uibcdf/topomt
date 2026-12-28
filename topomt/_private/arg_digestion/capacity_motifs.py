"""Argument contract for a parent-scoped probe-radius sweep."""

from topomt._private.smonitor import ArgumentError

from .digest import arg_digest
from .probe_access import _backend, _radii
from .shore_areas import _feature, _Reader


def _capacity_arguments(reader: _Reader) -> _Reader:
    return arg_digest(
        digestion_source=__name__, digestion_style='registry', standardizer=None
    )(reader)


def _sweep_radii(value, caller=None):
    if value is None:
        raise ArgumentError(
            arg_name='probe_radii',
            value=value,
            caller=caller,
            reason='Provide a length vector of probe radii.',
        )
    return _radii(value, caller=caller)


def _flag(name):
    def admit(value, caller=None):
        if type(value) is bool:
            return value
        raise ArgumentError(
            arg_name=name, value=value, caller=caller, reason='Expected a boolean.'
        )

    return admit


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'probe_radii': _sweep_radii,
    'include_chambers': _flag('include_chambers'),
    'include_chamber_chain': _flag('include_chamber_chain'),
    'backend': _backend,
}
