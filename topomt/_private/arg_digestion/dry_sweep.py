"""Argument contracts for probe-body volumes."""

from topomt._private.smonitor import ArgumentError

from .digest import arg_digest
from .shore_areas import _feature, _integer, _Reader, _width_in


def _dry_sweep_arguments(reader: _Reader) -> _Reader:
    """Keep this reader's volume contract separate from area requests."""
    return arg_digest(
        digestion_source=__name__,
        digestion_style='registry',
        standardizer=None,
    )(reader)


def _features(value, caller=None):
    ids = (value,) if isinstance(value, str) else value
    if (
        isinstance(ids, (list, tuple, set))
        and ids
        and all(isinstance(fid, str) and fid for fid in ids)
        and len(set(ids)) == len(ids)
    ):
        return tuple(sorted(ids))
    raise ArgumentError(
        arg_name='feature_ids',
        value=value,
        caller=caller,
        reason='Expected one feature ID or a nonempty list, tuple or set of distinct IDs.',
    )


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'feature_ids': _features,
    'tetrahedron_id': _integer('tetrahedron_id'),
    'depth': _integer('depth', 18),
    'source_depth': _integer('source_depth', 6),
    'max_steps': _integer('max_steps'),
    'max_width': _width_in('nm**3', 'volume'),
}
