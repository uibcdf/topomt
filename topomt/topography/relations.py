"""Evidence for a certified chamber's containment in its parent channel."""

from dataclasses import dataclass, replace
from typing import Literal

from .spatial_support import SpatialSupport


@dataclass(frozen=True, slots=True)
class PartOf:
    """Directed containment from a certified chamber to its captured channel.

    The mouth is an original exterior opening of the channel incident on this
    chamber. The portal and section are interior. The decimal and rational
    coordinate strings preserve the exact section convention. The numeric
    intervals use fixed nm² and nm³ units.
    """

    child_id: str
    parent_id: str
    child_support: SpatialSupport
    parent_support: SpatialSupport
    mouth_id: str
    mouth_support: SpatialSupport
    opening_id: int
    portal_id: int
    side: Literal['negative', 'positive']
    position_nm: tuple[str, ...]
    normal: tuple[str, ...]
    core_witness_nm: tuple[str, ...]
    volume_interval_nm3: tuple[float, float]
    portal_area_interval_nm2: tuple[float, float]

    @property
    def kind(self) -> Literal['part_of']:
        """Return the directed relation kind."""
        return 'part_of'

    @property
    def method(self) -> Literal['certified_axial_capacity']:
        """Return the producer of the containment evidence."""
        return 'certified_axial_capacity'

    def _renamed(self, old_id: str, new_id: str) -> 'PartOf':
        if old_id == self.child_id:
            return replace(self, child_id=new_id)
        if old_id == self.parent_id:
            return replace(self, parent_id=new_id)
        if old_id == self.mouth_id:
            return replace(self, mouth_id=new_id)
        return self
