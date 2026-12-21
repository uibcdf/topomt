"""Digest a registered parent ID and its optional cut in graph crossings."""

from .digest import arg_digest
from .shore_areas import _feature, _integer, _Reader


def _depth_arguments(reader: _Reader) -> _Reader:
    return arg_digest(
        digestion_source=__name__, digestion_style='registry', standardizer=None
    )(reader)


ARGUMENT_DIGESTERS = {
    'feature_id': _feature,
    'depth_cut_hops': _integer('depth_cut_hops', optional=True),
}
