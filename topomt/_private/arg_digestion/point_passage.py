"""Point and crossing selections on a captured DFND query."""

from .boundary_passage import _side
from .digest import arg_digest
from .probe_access import _backend, _position
from .shore_areas import _Reader


def _point_passage_arguments(reader: _Reader) -> _Reader:
    """Retain the supplied length units and exact input positions."""
    return arg_digest(
        digestion_source=__name__, digestion_style='registry', standardizer=None
    )(reader)


ARGUMENT_DIGESTERS = {
    'start': _position('start'),
    'end': _position('end'),
    'blocked_patch_ids': _side('blocked_patch_ids'),
    'blocked_seam_ids': _side('blocked_seam_ids'),
    'backend': _backend,
}
