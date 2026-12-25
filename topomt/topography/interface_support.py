"""Immutable, captured evidence for declared participants and a projected patch."""

from dataclasses import dataclass, field, fields
from fractions import Fraction
from itertools import pairwise
from typing import Literal

from .spatial_support import SpatialContext, SpatialSupport

PolygonNM = tuple[tuple[Fraction, ...], ...]
SubfootprintGroups = tuple[tuple[tuple[int, ...], ...], ...]


def _polygons_area_squared(polygons: tuple[PolygonNM, ...]) -> Fraction:
    # The stored polygons share a plane and winding. Their oriented area
    # vectors add, including when the physical linear areas are irrational.
    sides = tuple(
        side for polygon in polygons for side in pairwise(polygon + polygon[:1])
    )
    twice_area = (
        sum(a[j] * b[k] - a[k] * b[j] for a, b in sides)
        for j, k in ((1, 2), (2, 0), (0, 1))
    )
    return Fraction(sum(x * x for x in twice_area), 4)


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
    polygon_nm: PolygonNM
    area_nm2: Fraction | float

    @property
    def area_squared_nm4(self) -> Fraction:
        """Return the exact squared physical area of this section."""
        return _polygons_area_squared((self.polygon_nm,))


@dataclass(frozen=True, slots=True)
class ProjectedFootprintTopology:
    """Connectivity and bounded complement of a positive-area projection.

    Each component lists indices in the assessment's polygons_nm.
    Closed components join at a shared point or segment. Area components
    require a shared segment of positive length.
    """

    closed_components: tuple[tuple[int, ...], ...]
    area_components: tuple[tuple[int, ...], ...]
    hole_count: int
    attribution_json: str | None = field(default=None, compare=False, repr=False)


@dataclass(frozen=True, slots=True)
class ProjectedFootprintHole:
    """One bounded region of the planar complement, with internal islands."""

    boundary_nm: PolygonNM
    islands_nm: tuple[PolygonNM, ...] = ()

    @property
    def area_squared_nm4(self) -> Fraction:
        """Return the exact squared area, after excluding islands."""
        return _polygons_area_squared((self.boundary_nm, *self.islands_nm))

    @property
    def area_nm2(self) -> Fraction | float:
        """Return physical area in nm², with a float for an irrational root."""
        from topomt.dfnd.projected_interface import _root

        return _root(self.area_squared_nm4)


@dataclass(frozen=True, slots=True)
class ProjectedFootprintBoundaries:
    """Oriented boundary walks and individual holes of a projected union."""

    walks_nm: tuple[PolygonNM, ...]
    holes: tuple[ProjectedFootprintHole, ...]
    attribution_json: str | None = field(default=None, compare=False, repr=False)


@dataclass(frozen=True, slots=True)
class ProjectedInterfaceAssessment:
    """Exact projected geometry and its admission outcome at a captured query.

    Coordinates and squared measurements are rational in fixed nm units.
    An irrational area or gap is presented as a float. Zero area represents
    a line or point. None indicates absent area for the assessment outcome.
    """

    association_id: str
    context: SpatialContext
    axis: Literal['x', 'y', 'z'] | None
    maximum_gap_nm: Fraction
    status: Literal[
        'measured',
        'zero_area',
        'empty',
        'gap_excluded',
        'unsupported_geometry',
        'wet_carrier',
    ]
    gap_nm: Fraction | float | None = None
    projection_dimension: Literal[0, 1, 2] | None = None
    projected_area_nm2: Fraction | float | None = None
    polygon_nm: PolygonNM = ()
    area_nm2: Fraction | float | None = None
    carriers: tuple[InterfaceSectionPiece, ...] = ()
    support: SpatialSupport | None = None
    attribution_json: str | None = field(default=None, compare=False, repr=False)
    _normal: tuple[int, int, int] | None = field(default=None, repr=False)
    _gap_squared_nm2: Fraction | None = field(default=None, repr=False)
    opposite_face_contacts: tuple[InterfaceSectionPiece, ...] = ()
    wet_carrier_ids: tuple[int, ...] = ()
    subfootprint_atom_indices: SubfootprintGroups = ()
    _polygon_parts_nm: tuple[PolygonNM, ...] = field(default=(), repr=False)

    def __setstate__(self, state: list) -> None:
        # Older records can omit trailing exact geometry or carrier evidence.
        for index, item in enumerate(fields(self)):
            object.__setattr__(
                self, item.name, state[index] if index < len(state) else item.default
            )

    @property
    def normal(self) -> tuple[int, int, int]:
        """Return the primitive unoriented normal, with first nonzero entry positive."""
        if self._normal is not None:
            return self._normal
        assert self.axis is not None
        return {'x': (1, 0, 0), 'y': (0, 1, 0), 'z': (0, 0, 1)}[self.axis]

    @property
    def gap_squared_nm2(self) -> Fraction | None:
        """Return the exact squared perpendicular gap, when determined."""
        if self._gap_squared_nm2 is not None:
            return self._gap_squared_nm2
        return None if self.gap_nm is None else Fraction(self.gap_nm) ** 2

    @property
    def projected_area_squared_nm4(self) -> Fraction | None:
        """Return exact squared overlap area before the gap test."""
        return (
            None
            if self.projected_area_nm2 is None
            else _polygons_area_squared(self.polygons_nm)
        )

    @property
    def polygons_nm(self) -> tuple[PolygonNM, ...]:
        """Return projected parts in nm, with disjoint positive-area interiors."""
        return self._polygon_parts_nm or ((self.polygon_nm,) if self.polygon_nm else ())

    @property
    def area_squared_nm4(self) -> Fraction | None:
        """Return exact squared area for an admitted patch, line or point."""
        return None if self.area_nm2 is None else self.projected_area_squared_nm4

    def get_footprint_topology(self) -> ProjectedFootprintTopology | None:
        """Compute connectivity and holes of the captured projected geometry.

        Returns
        -------
        ProjectedFootprintTopology or None
            Exact component memberships and hole count for a projection of
            positive area. The projected geometry is used even when the gap
            or wet-carrier gate prevented registration. Empty projections,
            lines and points have no positive-area topology result.

        Examples
        --------
        >>> topology = patch.get_footprint_topology()  # doctest: +SKIP
        """
        from topomt.dfnd.projected_topology import _footprint_topology

        if self.projection_dimension != 2:
            return None
        return _footprint_topology(self.polygons_nm)

    def get_footprint_boundaries(self) -> ProjectedFootprintBoundaries | None:
        """Locate the boundary walks and individual holes of the projection.

        Returns
        -------
        ProjectedFootprintBoundaries or None
            Oriented walks in nm, bounded holes, and their island walks.
            Walks are implicitly closed and can repeat vertices at point
            contacts. A projection of lower dimension has no report.

        Examples
        --------
        >>> boundaries = patch.get_footprint_boundaries()  # doctest: +SKIP
        """
        from topomt.dfnd.projected_topology import _footprint_boundaries

        if self.projection_dimension != 2:
            return None
        return _footprint_boundaries(self.polygons_nm, self.normal)
