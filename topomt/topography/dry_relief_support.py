"""Exact dry relief geometry and competing subset hypotheses."""

from dataclasses import dataclass, field
from fractions import Fraction as F
from typing import Literal

from .spatial_support import SpatialContext, SpatialSupport


@dataclass(frozen=True, slots=True)
class DryReliefPiece:
    """One full-dimensional convex piece, stored as closed local faces in nm."""

    faces_nm: tuple[tuple[tuple[F, ...], ...], ...]
    volume_nm3: F


@dataclass(frozen=True, slots=True)
class DryReliefCarrier:
    """The clipped pieces on an original tetrahedron of the dry graph."""

    tetrahedron_id: int
    atom_indices: tuple[int, ...]
    pieces: tuple[DryReliefPiece, ...]

    @property
    def volume_nm3(self) -> F:
        """Return the exact sum over pieces with disjoint interiors."""
        return sum((p.volume_nm3 for p in self.pieces), F(0))


@dataclass(frozen=True, slots=True)
class DryReliefPartition:
    """Overlap and remainder of two declared hypotheses on the whole group."""

    hypotheses: tuple[tuple[int, ...], tuple[int, ...]]
    volumes_nm3: tuple[F, F]
    overlap_nm3: F
    unassigned_nm3: F
    status: Literal['unresolved', 'complete_fixed_partition']


@dataclass(frozen=True, slots=True)
class DryReliefAssessment:
    """Captured center-hull relief and its exact dry support, when admitted."""

    context: SpatialContext
    atom_indices: tuple[int, ...]
    axis: Literal['x', 'y', 'z']
    status: Literal[
        'measured', 'no_relief', 'unsupported_geometry', 'disconnected', 'wet_carrier'
    ]
    reference_planes: tuple[tuple[tuple[int, ...], F], ...] = ()
    volume_nm3: F | None = None
    carriers: tuple[DryReliefCarrier, ...] = ()
    partition: DryReliefPartition | None = None
    support: SpatialSupport | None = None
    attribution_json: str | None = field(default=None, compare=False, repr=False)

    def compare_extent(self, other: 'DryReliefAssessment') -> 'DryReliefComparison':
        """Compare two qualified volumes in their stored coordinates.

        Parameters
        ----------
        other : DryReliefAssessment
            Second qualified dry extent. For independent captures, supply
            results already expressed in the intended common frame.

        Returns
        -------
        DryReliefComparison
            Exact intersection and differences in nm³ with captured provenance.

        Raises
        ------
        ValueError
            Either result lacks a qualified dry volume.

        Examples
        --------
        >>> comparison = original.compare_extent(resampled)  # doctest: +SKIP
        """
        from topomt.dfnd.dry_relief_comparison import _compare_dry_extents

        return _compare_dry_extents(self, other)


@dataclass(frozen=True, slots=True)
class DryReliefComparison:
    """Exact volume overlap between two dry relief supports in stored coordinates."""

    first_support: SpatialSupport
    second_support: SpatialSupport
    first_volume_nm3: F
    second_volume_nm3: F
    intersection_nm3: F
    attribution_json: str | None = field(default=None, compare=False, repr=False)

    @property
    def first_only_nm3(self) -> F:
        """Return the portion of the first volume outside the second."""
        return self.first_volume_nm3 - self.intersection_nm3

    @property
    def second_only_nm3(self) -> F:
        """Return the portion of the second volume outside the first."""
        return self.second_volume_nm3 - self.intersection_nm3

    @property
    def symmetric_difference_nm3(self) -> F:
        """Return the sum of the two nonshared volumes."""
        return self.first_only_nm3 + self.second_only_nm3


@dataclass(frozen=True, slots=True)
class DryReliefOverlap:
    """Positive-volume intersection between two discovered dry candidates."""

    atom_groups: tuple[tuple[int, ...], tuple[int, ...]]
    volume_nm3: F


@dataclass(frozen=True, slots=True)
class DryReliefDiscovery:
    """Directional candidates and their qualifications on one captured query."""

    context: SpatialContext
    axis: Literal['x', 'y', 'z']
    status: Literal['assessed', 'no_candidates', 'unsupported_geometry']
    candidates: tuple[DryReliefAssessment, ...] = ()
    overlaps: tuple[DryReliefOverlap, ...] = ()
    attribution_json: str | None = field(default=None, compare=False, repr=False)

    def compare_candidates(
        self, other: 'DryReliefDiscovery'
    ) -> 'DryReliefDirectionComparison':
        """Compare measured candidate supports on the same captured query.

        Parameters
        ----------
        other : DryReliefDiscovery
            Discovery on the same input occurrence, mesh and probe query.

        Returns
        -------
        DryReliefDirectionComparison
            Exact positive intersections, connected groups of candidates
            and indices of unqualified or unmatched candidates.

        Raises
        ------
        ValueError
            The captures differ or one direction has no qualified reference.

        Examples
        --------
        >>> report = along_z.compare_candidates(along_x)  # doctest: +SKIP
        """
        from topomt.dfnd.dry_relief_comparison import _compare_directional_candidates

        return _compare_directional_candidates(self, other)


@dataclass(frozen=True, slots=True)
class DryReliefCandidateLink:
    """Positive intersection between two entries of the discovery reports."""

    first_index: int
    second_index: int
    extents: DryReliefComparison


@dataclass(frozen=True, slots=True)
class DryReliefCandidateGroup:
    """A connected group in the two-sided graph of positive intersections."""

    first_indices: tuple[int, ...]
    second_indices: tuple[int, ...]


@dataclass(frozen=True, slots=True)
class DryReliefDirectionComparison:
    """Candidate intersections without a unique-assignment rule."""

    context: SpatialContext
    first_axis: Literal['x', 'y', 'z']
    second_axis: Literal['x', 'y', 'z']
    links: tuple[DryReliefCandidateLink, ...]
    groups: tuple[DryReliefCandidateGroup, ...]
    first_without_overlap: tuple[int, ...]
    second_without_overlap: tuple[int, ...]
    first_unqualified: tuple[int, ...]
    second_unqualified: tuple[int, ...]
    attribution_json: str | None = field(default=None, compare=False, repr=False)
