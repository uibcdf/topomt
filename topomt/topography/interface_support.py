"""Immutable, captured evidence for declared participants and a projected patch."""

from dataclasses import dataclass, field
from fractions import Fraction
from typing import Literal

from .spatial_support import SpatialContext, SpatialSupport


@dataclass(frozen=True, slots=True)
class InterfaceParticipant:
    """One selected endpoint, using original source atom rows."""

    selection: str
    atom_indices: tuple[int, ...]


@dataclass(frozen=True, slots=True)
class InterfaceAssociation:
    """Declaration of two molecular selections on one captured frame."""

    association_id: str
    source_id: str
    structure_index: int
    participants: tuple[InterfaceParticipant, InterfaceParticipant]

    @property
    def origin(self) -> Literal['declared']:
        """Return the provenance of the association."""
        return 'declared'


@dataclass(frozen=True, slots=True)
class InterfaceSectionPiece:
    """Part of a projected patch supported by one original dry carrier."""

    tetrahedron_id: int
    atom_indices: tuple[int, ...]
    polygon_nm: tuple[tuple[Fraction, ...], ...]
    area_nm2: Fraction


@dataclass(frozen=True, slots=True)
class ProjectedInterfaceAssessment:
    """Exact projected geometry and its admission outcome at one dry query.

    Area and coordinates are rational numbers in fixed nm units. Zero area
    is a measured line or point. None indicates absent area for this outcome.
    An available support describes the admitted planar projection.
    """

    association_id: str
    context: SpatialContext
    axis: Literal['x', 'y', 'z']
    maximum_gap_nm: Fraction
    status: Literal[
        'measured', 'zero_area', 'empty', 'gap_excluded', 'unsupported_geometry'
    ]
    gap_nm: Fraction | None = None
    projection_dimension: Literal[0, 1, 2] | None = None
    projected_area_nm2: Fraction | None = None
    polygon_nm: tuple[tuple[Fraction, ...], ...] = ()
    area_nm2: Fraction | None = None
    carriers: tuple[InterfaceSectionPiece, ...] = ()
    support: SpatialSupport | None = None
    attribution_json: str | None = field(default=None, compare=False, repr=False)
