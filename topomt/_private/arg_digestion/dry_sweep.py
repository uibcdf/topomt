"""Argument contracts for probe sweep inside one or all dry cells."""

from .digest import arg_digest
from .shore_areas import _feature, _integer, _Reader, _width_in


def _dry_sweep_arguments(reader: _Reader) -> _Reader:
    """Keep this reader's volume contract separate from area requests."""
    return arg_digest(
        digestion_source=__name__,
        digestion_style='registry',
        standardizer=None,
    )(reader)


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'tetrahedron_id': _integer('tetrahedron_id'),
    'depth': _integer('depth', 18),
    'source_depth': _integer('source_depth', 6),
    'max_steps': _integer('max_steps'),
    'max_width': _width_in('nm**3', 'volume'),
}
