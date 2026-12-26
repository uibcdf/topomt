"""Typed relations backed by captured topographic evidence."""

from dataclasses import dataclass, field, replace
from fractions import Fraction
from typing import Literal

from .interface_support import InterfaceAssociation, ProjectedInterfaceAssessment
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


@dataclass(frozen=True, slots=True)
class InterfaceRealization:
    """Directed relation from a registered Interface to its association."""

    feature_id: str
    association: InterfaceAssociation
    patch: ProjectedInterfaceAssessment

    def __post_init__(self) -> None:
        if (
            self.patch.status != 'measured'
            or self.patch.support is None
            or self.patch.support.kind != 'projected_interface_patch'
            or self.patch.support.context != self.patch.context
            or self.patch.association_id != self.association.association_id
            or self.patch.context.source_id != self.association.source_id
            or self.patch.context.structure_index != self.association.structure_index
        ):
            raise ValueError(
                'A realization requires the admitted patch of its association.'
            )

    @property
    def kind(self) -> Literal['realizes']:
        """Return the directed relation kind."""
        return 'realizes'

    @property
    def support(self) -> SpatialSupport:
        """Return the captured geometry of the realization."""
        assert self.patch.support is not None
        return self.patch.support


@dataclass(frozen=True, slots=True)
class WetWallContact:
    """A wet feature reaches a certified disk on an incident dry shore.

    Piece and region IDs belong to the captured query. The carrier atom IDs
    refer to the original input. The disk is centered at ``shore_point_nm``
    and lies in ``shore_polygon_nm``. Its exact area is pi times
    ``radius_squared_nm2``. The placement also reaches ``past_beach_nm``
    inside the dry carrier. Each point is recorded in rational nm.
    """

    feature_id: str
    feature_support: SpatialSupport
    support: SpatialSupport
    piece_id: int
    region_id: int
    wet_tetrahedron_id: int
    dry_tetrahedron_id: int
    dry_component_key: str
    wet_atom_indices: tuple[int, ...]
    dry_atom_indices: tuple[int, ...]
    shore_polygon_nm: tuple[tuple[Fraction, ...], ...]
    probe_center_nm: tuple[Fraction, ...]
    shore_point_nm: tuple[Fraction, ...]
    past_beach_nm: tuple[Fraction, ...]
    radius_squared_nm2: Fraction
    source_attribution_json: str = field(compare=False, repr=False)
    attribution_json: str = field(compare=False, repr=False)

    @property
    def kind(self) -> Literal['reaches_shore']:
        """Return the directed relation kind."""
        return 'reaches_shore'

    def _renamed(self, feature_id: str) -> 'WetWallContact':
        return replace(self, feature_id=feature_id)
