import copy
from collections.abc import Iterable, Iterator, Mapping
from fractions import Fraction
from numbers import Integral
from types import MappingProxyType
from typing import Any, Literal, NotRequired, Optional, TypedDict, cast, overload

import molsysmt as msm

from topomt import pyunitwizard as puw
from topomt._private.arg_digestion.boundary_passage import _passage_arguments
from topomt._private.arg_digestion.capacity_motifs import _capacity_arguments
from topomt._private.arg_digestion.depth_motifs import _depth_arguments
from topomt._private.arg_digestion.dfnd_arguments import digest_dfnd_length
from topomt._private.arg_digestion.dry_sweep import _dry_sweep_arguments
from topomt._private.arg_digestion.feature_pose import _pose_arguments
from topomt._private.arg_digestion.layer_passage import _layer_passage_arguments
from topomt._private.arg_digestion.point_passage import _point_passage_arguments
from topomt._private.arg_digestion.probe_access import _access_arguments
from topomt._private.arg_digestion.route_access import _route_access_arguments
from topomt._private.arg_digestion.section_access import _section_access_arguments
from topomt._private.arg_digestion.section_exits import _section_exit_arguments
from topomt._private.arg_digestion.section_partition import _section_arguments
from topomt._private.arg_digestion.shore_areas import _shore_arguments
from topomt._private.arg_digestion.surface_passes import _surface_arguments
from topomt._private.arg_digestion.wall_profile import _composition_arguments
from topomt.features import (
    _FEATURE_PREFIXES,
    _FEATURE_TYPE_REGISTRY,
    Chamber,
    Interface,
    Protrusion,
)
from topomt.provider_output import ProviderRun
from topomt.topography.dry_relief_support import DryReliefAssessment, DryReliefDiscovery
from topomt.topography.input_context import InputContext
from topomt.topography.interface_support import (
    InterfaceAssociation,
    InterfaceParticipant,
    ProjectedInterfaceAssessment,
    SubfootprintGroups,
)
from topomt.topography.pose import (
    FeaturePoseEvaluation,
    FeaturePoseEvaluator,
    PoseReachEvaluation,
)
from topomt.topography.relations import InterfaceRealization, PartOf, WetWallContact
from topomt.topography.route_profile import FeatureRouteProfile
from topomt.topography.spatial_support import SpatialSupport, UnavailableSpatialSupport
from topomt.topography.wall_profile import FeatureWallProfile

from ..features.BaseFeature import (
    BaseFeature,
    FeatureID,
    FeatureType,
    ShapeType,
)
from ..features.Feature0D import Feature0D
from ..features.Feature1D import Feature1D
from ..features.Feature2D import Feature2D
from ._face_contacts import (
    FeatureAtomContacts,
    FeatureDrySweep,
    FeatureFaceContacts,
    FeatureLocalBeaches,
    FeatureOpeningAreas,
    FeaturePastBeachVolume,
    FeatureShoreAreas,
    FeatureShoreCoverage,
    FeatureShoreReach,
    FeatureWallAreas,
    FeatureWallPatches,
    SlabBoundary,
    SweptVolume,
)


class TopographyInfo(TypedDict):
    """Counts returned by ``Topography.info()``, retaining integer dimensions."""

    by_type: dict[FeatureType, int]
    by_shape: dict[ShapeType, int]
    by_dimensionality: dict[int, int]
    total: int


class _DepthOpening(TypedDict):
    mouth_id: FeatureID | None
    patch_ids: list[int]
    atom_indices: list[int]
    region_ids: list[int]


class _SectionRay(TypedDict):
    direction: list[int]
    hull_point_nm: list[str]
    status: Literal['clear', 'blocked', 'unresolved']
    patch_ids: list[int]
    opening_ids: list[int]
    terminal_role: Literal['terminal_a', 'terminal_b', 'other', 'ambiguous'] | None


class _SectionExitStation(TypedDict):
    position_nm: list[str]
    normal: list[int]
    region_ids: list[int]
    status: Literal['exit_witnessed', 'unresolved', 'unavailable']
    reason: str | None
    rays: list[_SectionRay]


class FeatureSectionExits(TypedDict):
    """Straight probe-center exits on sections of a registered wet feature."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    method: Literal['transverse_hull_rays']
    probe_radius_nm: float
    openings: dict[int, _DepthOpening]
    terminal_sides: tuple[tuple[int, ...], tuple[int, ...]] | None
    terminal_passage: Literal['connected'] | None
    stations: list[_SectionExitStation]
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _ConnectedSlab(TypedDict):
    lower_plane_point_nm: list[str]
    upper_plane_point_nm: list[str]
    thickness_squared_nm2: str


class _SectionAccessOpening(TypedDict):
    mouth_id: FeatureID | None
    witness_nm: list[str]
    witness_patch_ids: list[int]


class _SectionAccessPiece(TypedDict):
    witness_nm: list[str]
    witness_region_ids: list[int]
    caps_reached: list[Literal['lower', 'upper']]
    openings: dict[int, _SectionAccessOpening]
    unresolved_hull_points: int


class FeatureSectionAccess(TypedDict):
    """Connected probe-center destinations from a station in a plane or slab."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius_nm: float
    method: Literal['connected_section_access']
    position_nm: list[str]
    normal: list[int]
    slab: _ConnectedSlab | None
    selected_piece_id: int | None
    unassigned_piece_count: int
    pieces: dict[int, _SectionAccessPiece]
    boundary: NotRequired[SlabBoundary]
    status: Literal['reaches_hull', 'no_hull_access', 'unresolved', 'unavailable']
    reason: str | None
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _RouteAccessInterval(TypedDict):
    segment_index: int
    segment_fraction: list[str]
    arc_start: tuple[Any, Any]
    arc_end: tuple[Any, Any]
    slab: _ConnectedSlab
    normal: list[int]
    station_nm: list[str]
    status: Literal['reaches_hull', 'no_hull_access', 'unresolved', 'unavailable']
    reason: str | None
    piece_count: int
    unassigned_piece_count: int
    selected_piece_id: int | None
    caps_reached: list[Literal['lower', 'upper']]
    openings: dict[int, _SectionAccessOpening]
    unresolved_hull_points: int
    boundary: NotRequired[SlabBoundary]


class _RouteAccessLengths(TypedDict):
    route: tuple[Any, Any]
    sampled: tuple[Any, Any]
    no_hull_access: tuple[Any, Any]
    reaches_hull: tuple[Any, Any]
    unresolved: tuple[Any, Any]


class FeatureRouteAccess(TypedDict):
    """Connected support and opening witnesses along a supplied finite route."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius_nm: float
    method: Literal['connected_route_access']
    route_nm: list[list[str]]
    endpoint_opening_ids: list[list[int]]
    intervals: list[_RouteAccessInterval]
    status: Literal['measured', 'unavailable']
    reason: str | None
    failure_index: int | None
    length_intervals: _RouteAccessLengths | None
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _BoundaryEndpoint(TypedDict):
    patch_id: int
    opening_id: int
    component_id: int


class _BoundaryOwner(TypedDict):
    component_key: str
    feature_id: FeatureID | None
    feature_type: FeatureType | None
    reporting: Literal['registered', 'below_min_size', 'unregistered']
    openings: dict[int, _DepthOpening]
    shared_opening_ids: list[int]
    other_opening_ids: list[int]
    other_patch_ids: list[int]


class BoundaryPassage(TypedDict):
    """Finite owners and physical openings of two selected hull portions."""

    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius: Any
    by: Literal['atom', 'patch']
    selection: list[list[int]]
    sides: list[list[_BoundaryEndpoint]]
    status: Literal['connected', 'separate', 'empty_side']
    component_ids: list[int]
    components: dict[int, _BoundaryOwner]
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _AccessSample(TypedDict):
    probe_radius: Any
    result_key: str
    from_capture: bool
    fit: Literal['free', 'contact', 'overlap']
    access: Literal['open', 'enclosed', 'excluded', 'outside', 'unresolved']
    reason: str | None
    tetrahedron_ids: list[int]
    region_ids: list[int]
    patch_ids: list[int]
    component_id: int | None
    component_key: str | None
    feature_id: FeatureID | None
    feature_type: FeatureType | None
    reporting: Literal['registered', 'below_min_size', 'unregistered'] | None
    openings: dict[int, _DepthOpening] | None
    source_attribution: dict[str, Any] | None


class _PointEndpoint(_AccessSample):
    position_nm: list[str]
    hull: Literal['interior', 'boundary', 'outside', 'unresolved']


class _PointCrossing(TypedDict):
    region_ids: list[int]
    patch_ids: list[int]
    seam_id: int | None


class _PointRoute(TypedDict):
    region_ids: list[int]
    crossings: list[_PointCrossing]


class _PointReach(TypedDict):
    region_ids: list[int]
    opening_ids: list[int]
    patches_by_opening: dict[int, list[int]]


class PointPassage(TypedDict):
    """Passage between two fixed centers, optionally testing a virtual cut."""

    structure_index: int | None
    mesh_key: str
    result_key: str
    probe_radius: Any
    start: _PointEndpoint
    end: _PointEndpoint
    status: Literal['connected', 'cut', 'separate', 'unassigned']
    blocked_patch_ids: list[int]
    blocked_seam_ids: list[int]
    original_route: _PointRoute | None
    route: _PointRoute | None
    from_start: _PointReach | None
    from_end: _PointReach | None
    removed_crossings: list[_PointCrossing]
    restoring_crossings: list[_PointCrossing]
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _EscapeBounds(TypedDict):
    status: Literal[
        'bracketed', 'lower_bound_only', 'upper_bound_only', 'unresolved', 'outside'
    ]
    largest_open: Any | None
    smallest_enclosed: Any | None


class ProbeAccessProfile(TypedDict):
    """Strict probe fit and access from a single fixed position."""

    structure_index: int | None
    mesh_key: str
    result_key: str
    min_size: int
    position_nm: list[str]
    hull: Literal['interior', 'boundary', 'outside', 'unresolved']
    fit_limit_interval: tuple[Any, Any]
    enclosed_interval: tuple[Any, Any] | None
    escape: _EscapeBounds
    samples: list[_AccessSample]
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _DepthRegion(TypedDict):
    tetrahedron_id: int
    witness_nm: list[str]
    depth_hops: int | None


class _CenterVolume(TypedDict):
    status: Literal['bounded', 'unresolved']
    volume: Any | None
    interval: tuple[Any, Any]


class _RegionalVolume(_CenterVolume):
    tetrahedron_id: int
    atom_indices: list[int]
    witness_nm: list[str]


class _ProbeCentroid(TypedDict):
    status: Literal['bounded', 'unresolved']
    coordinates: Any | None
    interval: tuple[Any, Any] | None
    location: Literal['free', 'blocked', 'other_component', 'unresolved']
    component_id: int | None
    witness_region_id: int
    witness: Any


class FeatureCenterVolume(_CenterVolume):
    """Center volume and its disjoint contributions on one strict DFND parent."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius: Any
    method: Literal['power_edge_flux']
    regions: dict[int, _RegionalVolume]
    centroid: NotRequired[_ProbeCentroid]
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _AxialExtent(TypedDict):
    comparison_probe_radius: Any
    comparison_probe_radius_nm: str
    inner_endpoints_nm: list[list[str]]
    outer_endpoints_nm: list[list[str]]
    length_interval: tuple[Any, Any]


class _AxialThroat(TypedDict):
    position_nm: list[str]
    probe_capacity_interval: tuple[Any, Any]
    support_atom_indices: list[int]
    extent: _AxialExtent


class FeatureAxialThroat(TypedDict):
    """A bounded throat motif along a verified straight opening chord."""

    feature_id: FeatureID
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    method: Literal['straight_opening_chord']
    probe_radius_nm: float
    opening_ids: list[int]
    axis_nm: list[list[str]] | None
    axis_sources: list[
        Literal['opening_center', 'projected_opening_center', 'patch_witness']
    ]
    candidates_nm: list[list[str]]
    status: Literal['located', 'unavailable', 'unresolved', 'ambiguous']
    reason: str | None
    throat: _AxialThroat | None
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class FeatureRouteClearance(TypedDict):
    """Collision clearance and limiting positions on a supplied polyline."""

    feature_id: FeatureID
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    method: Literal['polyline_clearance']
    probe_radius_nm: float
    route_nm: list[list[str]]
    endpoint_opening_ids: list[list[int]]
    limiting_positions: list[dict[str, Any]]
    capacity_interval: tuple[Any, Any] | None
    status: Literal['measured', 'unavailable', 'unresolved']
    reason: str | None
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _SectionPart(TypedDict):
    side: Literal['negative', 'positive']
    witness_nm: list[str]
    opening_ids: list[int]
    regions: dict[int, tuple[Any, Any]]
    volume_interval: tuple[Any, Any] | None


class _SectionPortal(TypedDict):
    part_ids: list[int]
    witness_nm: list[str]


class _PlanePortal(_SectionPortal):
    area_interval: NotRequired[tuple[Any, Any]]
    area_status: NotRequired[Literal['bounded', 'unresolved']]


class _SectionRemainder(TypedDict):
    part_ids: list[int]
    opening_ids: list[int]


class FeatureSectionPartition(TypedDict):
    """Clipped connected supports and finite bypasses across a physical plane."""

    feature_id: FeatureID
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius_nm: float
    position_nm: list[str]
    normal: list[str]
    method: Literal['strict_plane_patch']
    parts: dict[int, _SectionPart]
    portals: dict[int, _PlanePortal]
    selected_portal: int | None
    remaining_components: list[_SectionRemainder]
    status: Literal['separating', 'bypass', 'unavailable']
    reason: str | None
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _JointPlane(TypedDict):
    normal: list[int]
    offset_nm: str
    stations_nm: list[list[str]]
    blocked_patch_witnesses_nm: list[list[str]]


class _JointPart(TypedDict):
    sector: list[int]
    witness_nm: list[str]
    opening_ids: list[int]
    regions: dict[int, tuple[Any, Any]]
    volume_interval: tuple[Any, Any] | None


class _JointPortal(_SectionPortal):
    plane_id: int
    blocked: bool


class _JointRemainder(_SectionRemainder):
    boundary_portal_ids: list[int]
    regions: dict[int, tuple[Any, Any]]
    volume_interval: tuple[Any, Any] | None


class FeatureJointPartition(TypedDict):
    """Connected pieces when selected planar patches are blocked together."""

    feature_id: FeatureID
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius_nm: float
    method: Literal['strict_joint_plane_patches']
    partition_key: str | None
    unavailable_sections: list[int]
    planes: list[_JointPlane]
    parts: dict[int, _JointPart]
    portals: dict[int, _JointPortal]
    blocked_portals: list[int]
    remaining_components: list[_JointRemainder]
    status: Literal['separating', 'bypass', 'unavailable']
    reason: str | None
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class ShapeExtentSupport(TypedDict):
    """Measured support from one disjoint group of partition parts."""

    part_ids: list[int]
    opening_ids: list[int]
    region_ids: list[int]
    support_atom_indices: list[int]
    volume_interval: tuple[Any, Any]


class FeatureShapeExtents(TypedDict):
    """Caller-assigned local shapes, competing claims and unassigned space."""

    feature_id: FeatureID
    spatial_support: SpatialSupport
    partition_key: str
    observations: dict[str, ShapeExtentSupport]
    unassigned: ShapeExtentSupport
    competing: ShapeExtentSupport
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class FeatureJunctionCandidates(TypedDict):
    """Junction hypotheses and their support on one captured strict DFN."""

    feature_id: FeatureID
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius_nm: float
    method: Literal['terminal_triple_hops']
    openings: dict[int, dict[str, Any]]
    regions: dict[int, dict[str, Any]]
    crossings: list[dict[str, Any]]
    topologies: list[dict[str, Any]]
    topology_status: Literal['consistent', 'ambiguous'] | None
    inference: dict[str, Any] | None
    status: Literal['candidates', 'unavailable', 'unresolved']
    reason: str | None
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _JunctionPortal(_SectionPortal):
    plane_id: int


class _JunctionExtent(TypedDict):
    part_ids: list[int]
    alternatives: list[str]
    volume_interval: tuple[Any, Any] | None


class _FeatureSectionEvaluation(TypedDict):
    feature_id: FeatureID
    component_id: int | None
    component_key: str | None
    result_key: str | None
    mesh_key: str | None
    structure_index: int | None
    probe_radius_nm: float | None
    center_nm: list[str]
    center_region_ids: list[int]
    openings: dict[int, _DepthOpening]
    alternatives: dict[str, dict[str, Any]]
    planes: list[_JointPlane]
    parts: dict[int, _JointPart]
    portals: dict[int, _JunctionPortal]
    extent_status: Literal['single_extent', 'multiple_extents'] | None
    extents: list[_JunctionExtent]
    common_part_ids: list[int]
    common_extent_groups: list[list[int]]
    possible_part_ids: list[int]
    disputed_part_ids: list[int]
    volume_intervals: dict[str, tuple[Any, Any]] | None
    status: Literal['supported', 'unavailable', 'unresolved']
    reason: str | None
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any] | None


class FeatureJunctionEvaluation(_FeatureSectionEvaluation):
    """Physical support of a supplied junction point and boundary alternatives."""

    method: Literal['three_mouth_section_evaluation']


class FeatureChamberEvaluation(_FeatureSectionEvaluation):
    """Extent supported by supplied chamber windows on one captured channel."""

    method: Literal['chamber_section_evaluation']
    source_id: str | None


class FeatureChannelMotifs(TypedDict):
    """Inferred spatial motifs and evidence retained by the parent Channel."""

    feature_id: FeatureID
    component_id: int | None
    component_key: str | None
    result_key: str | None
    mesh_key: str | None
    structure_index: int | None
    probe_radius_nm: float | None
    openings: dict[int, _DepthOpening]
    evidence: dict[str, Any]
    motifs: list[dict[str, Any]]
    strategy: str | None
    overlay: dict[str, Any] | None
    status: Literal['supported', 'unavailable', 'unresolved']
    reason: str | None
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any] | None


class _ClassVolume(TypedDict):
    status: Literal['bounded', 'unresolved', 'exact']
    volume: Any | None
    interval: tuple[Any, Any]


class _ComponentVolume(_CenterVolume):
    component_key: str
    feature_id: FeatureID | None
    reporting: Literal['registered', 'below_min_size', 'unregistered']
    region_ids: list[int]
    opening_ids: list[int]
    access: Literal['ocean', 'enclosed']


class CenterVolumeBalance(TypedDict):
    """Probe-center volumes in the complete hull of a captured atomic selection."""

    fit: _ClassVolume
    ocean: _ClassVolume
    enclosed: _ClassVolume
    components: dict[int, _ComponentVolume]
    min_size: int
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius: Any
    method: Literal['power_edge_flux']
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class FeatureDepthProfile(TypedDict):
    """Nearest-opening depth for one registered strict DFND parent."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    structure_index: int | None
    length_unit: Literal['nm']
    probe_radius_nm: float
    distance_unit: Literal['interior_crossings']
    status: Literal['open', 'enclosed']
    openings: dict[int, _DepthOpening]
    regions: dict[int, _DepthRegion]
    max_depth_hops: int | None
    deepest_region_ids: list[int]
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _DepthMotifRegion(_DepthRegion):
    atom_indices: list[int]


class _DepthCore(TypedDict):
    core_id: int
    depth_hops: int
    plateau_region_ids: list[int]
    first_join_depth_hops: int | None


class _DepthCrossing(TypedDict):
    region_ids: list[int]
    patch_ids: list[int]
    seam_ids: list[int]


class _DepthSaddleContact(TypedDict):
    core_ids: list[int]
    crossings: list[_DepthCrossing]


class _DepthPass(TypedDict):
    region_ids: list[int]
    contacts: list[_DepthSaddleContact]


class _DepthSaddle(TypedDict):
    depth_hops: int
    joining_core_groups: list[list[int]]
    passes: list[_DepthPass]


class _DepthCutGroup(TypedDict):
    region_ids: list[int]
    core_ids: list[int]


class _DepthCut(TypedDict):
    depth_hops: int
    groups: list[_DepthCutGroup]


class FeatureDepthMotifs(TypedDict):
    """Depth cores and joining passes on the captured finite wet graph."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    length_unit: Literal['nm']
    probe_radius_nm: float
    distance_unit: Literal['interior_crossings']
    method: Literal['nearest_opening_bottom_up']
    status: Literal['resolved', 'enclosed']
    openings: dict[int, _DepthOpening]
    regions: dict[int, _DepthMotifRegion]
    cores: list[_DepthCore]
    saddles: list[_DepthSaddle]
    cut: _DepthCut | None
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _RadiusLink(TypedDict):
    larger_id: int
    smaller_id: int | None
    receiving_region_ids: list[int]
    receiving_patch_ids: list[int]
    reason: NotRequired[str]


class _CapacitySupport(TypedDict):
    id: int
    witness_atom_indices: list[int]
    witness_nm: list[str]


class _CapacityRegion(_CapacitySupport):
    region_ids: list[int]
    opening_ids: list[int]
    witness_region_id: int
    core_ids: NotRequired[list[int]]


class _CapacityOpening(_CapacitySupport):
    component_id: int
    patch_ids: list[int]
    witness_patch_id: int


class _CapacityCut(TypedDict):
    probe_radius_nm: float
    result_key: str
    from_capture: bool
    membership_complete: bool
    unplaced_region_links: list[_RadiusLink]
    regions: list[_CapacityRegion]
    openings: list[_CapacityOpening]
    source_attribution: dict[str, Any] | None


class _RadiusMerge(TypedDict):
    larger_ids: list[int]
    smaller_id: int


class _RadiusEvents(TypedDict):
    complete: bool
    links: list[_RadiusLink]
    joins: list[_RadiusMerge] | None
    first_seen_ids: list[int] | None


class _CapacityEscape(TypedDict):
    larger_id: int
    smaller_id: int
    opening_ids: list[int]


class _FiniteCrossingRoute(TypedDict):
    region_ids: list[int]
    crossings: list[_DepthCrossing]


class _CapacityRoute(_FiniteCrossingRoute):
    larger_component_ids: list[int]


class _CapacityJoin(TypedDict):
    smaller_component_id: int
    larger_component_ids: list[int]
    routes: list[_CapacityRoute]


class _CapacityInterval(TypedDict):
    larger_probe_nm: float
    smaller_probe_nm: float
    larger_result_key: str
    smaller_result_key: str
    intermediate_topology: Literal['unmeasured']
    regions: _RadiusEvents
    openings: _RadiusEvents
    escapes: list[_CapacityEscape] | None
    join_witnesses: list[_CapacityJoin] | None


class _CapacityCore(TypedDict):
    core_id: int
    first_seen_component_id: int
    first_seen_result_key: str
    capacity_interval_nm: tuple[float, float | None]
    first_join_interval_nm: tuple[float, float] | None
    prominence_interval_nm: tuple[float, float | None] | None


class FeatureCapacityMotifs(TypedDict):
    """Sampled capacity cores and verified joins on a captured wet parent."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius_nm: float
    method: Literal['sampled_probe_capacity']
    status: Literal['resolved', 'unresolved']
    openings: dict[int, _DepthOpening]
    levels: list[_CapacityCut]
    intervals: list[_CapacityInterval]
    cores: list[_CapacityCore] | None
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _AxialCoreSupport(TypedDict):
    probe_radius_nm: float
    result_key: str
    component_id: int
    region_ids: list[int]
    opening_ids: list[int]


class _AxialCapacityCore(TypedDict):
    core_id: int
    position_interval_nm: list[list[str]]
    witness_nm: list[str]
    capacity_interval_nm: list[str]
    first_join_capacity_interval_nm: list[str]
    first_join_throat_indices: list[int]
    prominence_interval_nm: list[str]
    probe_bracket_nm: tuple[float, float]
    atom_indices: list[int]
    region_ids: list[int]
    support: _AxialCoreSupport | None


class _AxialCapacityCut(TypedDict):
    result_key: str
    component_ids: list[int | None]
    anchor_region_ids: list[list[int]]
    route: _FiniteCrossingRoute | None


class _AxialCapacityThroat(TypedDict):
    core_ids: list[int]
    position_nm: list[str]
    capacity_interval_nm: list[str]
    atom_indices: list[int]
    passing_probe_nm: float
    failing_probe_nm: float
    passing: _AxialCapacityCut
    failing: _AxialCapacityCut
    status: Literal['verified', 'unresolved']
    routes_nm: list[list[list[str]]]


class _AxialChamberSection(TypedDict):
    position_nm: list[str]
    normal: list[str]
    status: Literal['separating', 'bypass', 'unavailable']
    part_count: int
    portal_count: int


class _AxialChamberPortal(_SectionPortal):
    portal_id: int
    core_ids: list[int]
    limiting_atom_indices: list[int]
    area_interval: tuple[Any, Any]


class _AxialChamberMotif(TypedDict):
    kind: Literal['chamber']
    part_id: int
    core_id: int
    side: Literal['negative', 'positive']
    witness_nm: list[str]
    core_witness_nm: list[str]
    opening_id: int
    mouth_id: FeatureID | None
    volume_interval: tuple[Any, Any]
    regions: dict[int, tuple[Any, Any]]
    spatial_support: SpatialSupport | UnavailableSpatialSupport


class _AxialChambers(TypedDict):
    status: Literal['resolved', 'unresolved', 'unavailable']
    reason: str | None
    section: _AxialChamberSection | None
    portal: _AxialChamberPortal | None
    motifs: list[_AxialChamberMotif]
    shared_region_ids: list[int]


class _AxialChainRoom(TypedDict):
    part_id: int
    core_id: int
    witness_nm: list[str]
    opening_ids: list[int]
    mouth_ids: list[FeatureID | None]
    portal_sides: dict[int, Literal['negative', 'positive']]
    volume_interval: tuple[Any, Any]
    regions: dict[int, tuple[Any, Any]]


class _AxialChainPortal(_SectionPortal):
    throat_index: int
    position_nm: list[str]
    normal: list[int]
    area_interval: tuple[Any, Any]


class _AxialChamberChain(TypedDict):
    status: Literal['resolved', 'unresolved', 'unavailable']
    reason: str | None
    partition_key: str | None
    rooms: list[_AxialChainRoom]
    portals: list[_AxialChainPortal]


class FeatureAxialCapacity(TypedDict):
    """Spatially certified adjoining chambers and throats on an axial support."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius_nm: float
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]
    method: Literal['certified_axial_capacity']
    status: Literal['resolved', 'unresolved', 'unavailable']
    reason: str | None
    axis_nm: list[list[str]] | None
    opening_ids: list[int]
    contained_atom_indices: list[int]
    cores: list[_AxialCapacityCore]
    throats: list[_AxialCapacityThroat]
    chambers: NotRequired[_AxialChambers]
    chamber_chain: NotRequired[_AxialChamberChain]


class _WallChartFrame(TypedDict):
    chart_axes: list[int]
    normal_axis: int
    normal_sign: int
    plane_coordinate_nm: str


class _WallWitness(TypedDict):
    xy_nm: list[str]
    lift_nm: list[str]
    region_ids: list[int]
    regions_by_atom: dict[int, list[int]]


class _WallBasin(TypedDict):
    height2_nm2: str
    vertices_xy_nm: list[list[str]]
    atom_indices: list[int]
    witnesses: list[_WallWitness]


class _WallPass(TypedDict):
    xy_nm: list[str]
    limiting_atoms: list[int]
    support_edges: list[list[list[str]]]
    witness: _WallWitness


class _WallLayerSeparation(TypedDict):
    status: Literal['separate', 'unresolved']
    thickness_nm: str
    endpoint_groups: list[list[int]]
    ball_groups: list[list[int]]


class _WallDepthJoin(TypedDict):
    depth_hops: int
    endpoint_depths_hops: list[list[int]]
    region_ids: list[int]


class _WallInterior(TypedDict):
    status: Literal['connected']
    route: _FiniteCrossingRoute
    depth_join: _WallDepthJoin | None


class FeatureSurfacePasses(TypedDict):
    """First wall-height passes and the separate finite interior route."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius_nm: float
    method: Literal['coplanar_wall_height']
    wall_atom_indices: list[int]
    frame: _WallChartFrame | None
    openings: dict[int, _DepthOpening]
    basins: list[_WallBasin]
    passes: list[_WallPass]
    interior: _WallInterior | None
    layer_separation: _WallLayerSeparation | None
    first_join_height2_nm2: str | None
    first_join_height_interval_nm: tuple[str, str] | None
    status: Literal['connected', 'separate', 'unresolved']
    reason: str | None
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _LayerAnchor(TypedDict):
    position_nm: list[str]
    fit: Literal['free', 'contact', 'overlap']
    hull: Literal['interior', 'boundary', 'outside', 'unresolved']
    component_id: int | None
    region_ids: list[int]
    reason: str | None


class _LayerPartition(TypedDict):
    status: Literal['connected', 'separate', 'unavailable']
    anchor_groups: list[list[int]]


class _LayerInteriorRoute(TypedDict):
    start_anchor: int
    end_anchor: int
    route: _FiniteCrossingRoute


class _LayerGap(TypedDict):
    witness_nm: list[str]
    anchor_indices: list[int]
    connects_opposite_anchors: bool


class _LayerSeparatorGaps(TypedDict):
    status: Literal['intersects', 'no_interior_chord', 'unavailable']
    gaps: list[_LayerGap]


class _LayerSeparator(TypedDict):
    normal: list[int]
    offset_nm: str


class _LayerPassage(TypedDict):
    plane_offset_nm: str
    anchors: list[_LayerAnchor]
    section: _LayerPartition
    capped_volume: _LayerPartition | None
    interior_routes: list[_LayerInteriorRoute]
    separators: dict[str, _LayerSeparatorGaps]


class FeatureLayerPassage(TypedDict):
    """Connectivity of supplied anchors in sections and capped volumes."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius_nm: float
    method: Literal['finite_layer_passage']
    normal: list[int]
    lower_plane_offset_nm: str | None
    openings: dict[int, _DepthOpening]
    separators: dict[str, _LayerSeparator]
    layers: list[_LayerPassage]
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _WallEventContact(TypedDict):
    kinds: list[
        Literal['sphere_contact', 'sphere_extremum', 'hull_contact', 'hull_vertex']
    ]
    position_interval_nm: list[list[str]]
    atom_indices: list[int]
    on_hull: bool
    occluded: bool
    aperture_change: Literal['opens', 'closes'] | None


class _WallEventLevel(TypedDict):
    height_interval_nm: list[str]
    order: Literal['isolated', 'coincident', 'unresolved']
    contacts: list[_WallEventContact]
    before_band: int | None
    after_band: int | None


class _WallEventGap(_LayerGap):
    region_ids: list[int]


class _WallEventBand(TypedDict):
    height_nm: str
    anchors_nm: list[list[str]]
    anchor_groups: list[list[int]]
    status: Literal['intersects', 'no_interior_chord']
    gaps: list[_WallEventGap]


class _WallEventSweep(_LayerSeparator):
    status: Literal['evaluated', 'no_interior_separator']
    boundary_contacts: dict[Literal['lower', 'upper'], list[_WallEventContact]]
    bands: list[_WallEventBand]
    events: list[_WallEventLevel]


class FeatureWallEvents(TypedDict):
    """Critical contacts on supplied separators and nearby sectional samples."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius_nm: float
    method: Literal['separator_wall_events']
    normal: list[int]
    window_offsets_nm: list[str]
    status: Literal['evaluated', 'unavailable']
    reason: str | None
    separators: dict[str, _WallEventSweep]
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _SupportedWallJoin(TypedDict):
    event_index: int
    contact_index: int
    atom_indices: list[int]
    gap_witness_nm: list[str]
    gap_region_ids: list[int]
    gap_bounding_atoms: list[int]
    wall_regions_by_atom: dict[int, list[int]]


class _InferredWallSeparator(_WallEventSweep):
    support_atom_indices: list[int]
    supported_joins: list[_SupportedWallJoin]


class _WallPassMotif(_SupportedWallJoin):
    kind: Literal['wall_pass']
    height_interval_nm: list[str]
    position_interval_nm: list[list[str]]
    separator: _LayerSeparator


class FeatureWallSeparatorInference(TypedDict):
    """Supported plane candidates and evidence of their local wall joins."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius_nm: float
    method: Literal['wall_separator_inference']
    normal: list[int]
    window_offsets_nm: list[str]
    wall_atom_indices: list[int]
    pair_count: int
    triplet_count: int
    max_triplets: int
    status: Literal['resolved', 'ambiguous', 'unresolved', 'unavailable']
    reason: str | None
    rejected: dict[str, int]
    candidates: list[_InferredWallSeparator]
    motifs: list[_WallPassMotif]
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _MouthPassage(TypedDict):
    distance_hops: int
    first_exit_probability: float


class _ChannelRegion(TypedDict):
    tetrahedron_id: int
    witness_nm: list[str]
    mouths: dict[FeatureID, _MouthPassage]


class ChannelMouthProfile(TypedDict):
    """Passage from each finite region to the registered mouths at one probe radius."""

    feature_id: FeatureID
    result_key: str
    component_id: int
    component_key: str
    probe_radius_nm: float
    distance_unit: Literal['interior_crossings']
    jump_rule: Literal['uniform_per_free_crossing']
    mouths: dict[FeatureID, int]
    regions: dict[int, _ChannelRegion]
    scientific_attribution: dict[str, Any]


# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# Main class
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━


class Topography(Mapping[str, BaseFeature]):
    """Map result-local IDs to the topographic features found in a molecular system.

    Use ``get_features`` to select a type, shape or dimension. Use ``parents_of``
    and ``children_of`` to follow relations between registered findings.
    Each feature retains the evidence supplied by its method.
    """

    def __init__(
        self,
        molecular_system: Any | None = None,
        selection: Any = 'all',
        structure_indices: int = 0,
        features: list[BaseFeature] | None = None,
    ) -> None:
        # main store: id → feature
        self._features: dict[FeatureID, BaseFeature] = {}
        self._spatial_supports: dict[
            FeatureID, SpatialSupport | UnavailableSpatialSupport
        ] = {}
        self.provider_runs: dict[str, ProviderRun] = {}

        # derived indexes
        self._by_dimensionality: dict[int, set[FeatureID]] = {
            0: set(),
            1: set(),
            2: set(),
        }
        self._by_shape: dict[ShapeType, set[FeatureID]] = {
            'concavity': set(),
            'convexity': set(),
            'mixed': set(),
            'boundary': set(),
            'point': set(),
        }
        self._by_type: dict[FeatureType, set[FeatureID]] = {}

        # parent/child relations (by id)
        self._children_of: dict[FeatureID, set[FeatureID]] = {}
        self._parents_of: dict[FeatureID, set[FeatureID]] = {}
        # Each certified chamber has one directed containment relation.
        self._part_of: dict[FeatureID, PartOf] = {}
        self._interface_associations: dict[str, InterfaceAssociation] = {}
        self._interface_patches: dict[FeatureID, ProjectedInterfaceAssessment] = {}
        self._dry_reliefs: dict[FeatureID, DryReliefAssessment] = {}
        self._wet_wall_contacts: dict[FeatureID, tuple[WetWallContact, ...]] = {}

        # molecular system references
        self._molecular_system: Any | None = None
        self._molsys: Any | None = None
        self._input_context: InputContext | None = None
        self.selection = selection
        self.structure_indices = structure_indices

        if molecular_system is not None:
            self._molecular_system = molecular_system
            self._molsys = msm.convert(
                molecular_system,
                selection=selection,
                structure_indices=structure_indices,
                to_form='molsysmt.MolSys',
            )

        if features is not None:
            for feature in features:
                self.add_feature(feature)

    # -----------------
    # Mapping interface
    # -----------------

    def __repr__(self) -> str:
        parts = ', '.join(f'{ftype}={len(ids)}' for ftype, ids in self._by_type.items())
        return f'<TopoMT Topography total={len(self)} {parts}>'

    def __getitem__(self, feature_id: FeatureID) -> BaseFeature:
        """Allow: topo["Pock001"] → feature with feature_id == "Pock001"."""
        return self._features[feature_id]

    def __iter__(self) -> Iterator[str]:
        return iter(self._features)

    def __len__(self) -> int:
        return len(self._features)

    def copy(self, deep: bool = True) -> 'Topography':
        """Copy the analysis state into an independent feature registry.

        Parameters
        ----------
        deep : bool, optional
            If True (default), recursively copy analysis payloads. If False,
            copy payloads shallowly; nested scientific data may remain shared.
            Both modes copy registry indexes and relation sets independently
            and bind the copied features to the new Topography.

        Returns
        -------
        Topography
            The copied analysis with its own feature registry.

        Notes
        -----
        Shallow copies support independent add, remove, rename, replace and
        connect operations. They do not isolate mutation of nested analysis
        payloads; use a deep copy when that isolation is required.

        Examples
        --------
        >>> from topomt import Topography
        >>> original = Topography()
        >>> copied = original.copy(deep=False)
        >>> copied.add_new_feature('pocket')
        'POC-1'
        >>> len(original), len(copied)
        (0, 1)
        """
        return copy.deepcopy(self) if deep else copy.copy(self)

    def __copy__(self):
        new_topography = type(self).__new__(type(self))
        for name, value in self.__dict__.items():
            if name == '_features':
                continue
            if name in (
                '_by_dimensionality',
                '_by_shape',
                '_by_type',
                '_children_of',
                '_parents_of',
            ):
                # Each registry owns its mutable membership and adjacency sets.
                copied_value = {key: ids.copy() for key, ids in value.items()}
            else:
                copied_value = copy.copy(value)
            setattr(new_topography, name, copied_value)
        new_topography._features = {}
        for feature_id, feature in self._features.items():
            new_feature = feature.copy(deep=False)
            new_feature._topography = new_topography
            new_topography._features[feature_id] = new_feature
        return new_topography

    def __deepcopy__(self, memo):
        new_topography = type(self).__new__(type(self))
        memo[id(self)] = new_topography
        for name, value in self.__dict__.items():
            setattr(new_topography, name, copy.deepcopy(value, memo))
        for feature in new_topography._features.values():
            feature._topography = new_topography
        return new_topography

    def __setstate__(self, state: dict[str, Any]) -> None:
        self.__dict__.update(state)
        self.__dict__.setdefault('_spatial_supports', {})
        self.__dict__.setdefault('_part_of', {})
        self.__dict__.setdefault('_interface_associations', {})
        self.__dict__.setdefault('_interface_patches', {})
        self.__dict__.setdefault('_dry_reliefs', {})
        self.__dict__.setdefault('_wet_wall_contacts', {})

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    # internal helpers
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

    @property
    def features(self) -> Mapping[FeatureID, BaseFeature]:
        """Read the feature registry. Use registry methods to change membership."""
        return MappingProxyType(self._features)

    @property
    def attribution(self) -> Optional[dict[str, Any]]:
        """Return detached scientific bibliography, or None if unrecorded."""
        from topomt._ackredit import attribution_of

        return attribution_of(self)

    def add_provider_run(self, run: ProviderRun) -> None:
        """Register an independent, recoverable provider-result snapshot."""
        existing = self.provider_runs.get(run.run_id)
        if existing is not None and existing != run:
            raise ValueError(f'Conflicting provider run ID: {run.run_id}')
        self.provider_runs[run.run_id] = run

    @property
    def input_context(self) -> InputContext | None:
        """Historical selected input when the analysis engine captures it.

        Returns
        -------
        InputContext or None
            Read-only context, or None for an unadopted analysis route.
            Recovery returns selected local atom order, with an explicit source
            map. The molecular_system compatibility reference can remain live.
        """
        return self._input_context

    @property
    def molecular_system(self) -> Any | None:
        """Original input reference; use input_context for historical recovery."""
        return self._molecular_system

    @molecular_system.setter
    def molecular_system(self, value: Any | None) -> None:
        if (
            self._features
            or self.provider_runs
            or self._input_context is not None
            or hasattr(self, 'dfnd')
        ):
            raise ValueError(
                'Cannot retarget an analysis; construct a new Topography instead.'
            )
        converted = (
            None
            if value is None
            else msm.convert(
                value,
                selection=self.selection,
                structure_indices=self.structure_indices,
                to_form='molsysmt.MolSys',
            )
        )
        self._molecular_system = value
        self._molsys = converted

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    # public: add_feature and add_new_feature
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

    @staticmethod
    def _validate_feature_id(feature_id: FeatureID) -> None:
        if not isinstance(feature_id, str):
            raise TypeError('feature_id must be a string')
        if not feature_id:
            raise ValueError('feature_id must not be empty')

    def _validate_new_feature(
        self, feature: BaseFeature, *, allowed_id: FeatureID | None = None
    ) -> None:
        if not isinstance(feature, BaseFeature):
            raise TypeError('feature must be a BaseFeature')
        if feature._topography is not None and feature._topography is not self:
            raise ValueError('Feature belongs to a different Topography.')
        if feature.feature_id is not None:
            self._validate_feature_id(feature.feature_id)
            if (
                feature.feature_id in self._features
                and feature.feature_id != allowed_id
            ):
                raise ValueError(
                    f"Feature ID '{feature.feature_id}' is already registered."
                )
        if feature.feature_type is None:
            raise ValueError('feature_type must be defined')

    def _add_to_indexes(self, feature: BaseFeature) -> None:
        self._by_dimensionality.setdefault(feature.dimensionality, set()).add(
            feature.feature_id
        )
        self._by_shape.setdefault(feature.shape_type, set()).add(feature.feature_id)
        self._by_type.setdefault(feature.feature_type, set()).add(feature.feature_id)

    def _remove_from_indexes(self, feature: BaseFeature) -> None:
        self._by_dimensionality.get(feature.dimensionality, set()).discard(
            feature.feature_id
        )
        self._by_shape.get(feature.shape_type, set()).discard(feature.feature_id)
        self._by_type.get(feature.feature_type, set()).discard(feature.feature_id)

    def add_feature(self, feature: BaseFeature) -> FeatureID | None:
        """Atomically add a feature and update all derived indexes."""
        if isinstance(feature, BaseFeature) and feature.feature_type == 'chamber':
            raise ValueError('Register chambers through their certified channel.')
        if isinstance(feature, Interface):
            raise ValueError('Register a projected interface through its association.')
        if isinstance(feature, Protrusion):
            raise ValueError('Register a protrusion through its captured dry relief.')
        return self._add_feature(feature, None)

    def _add_feature(
        self,
        feature: BaseFeature,
        spatial_support: SpatialSupport | UnavailableSpatialSupport | None,
    ) -> FeatureID | None:
        if (
            isinstance(feature, BaseFeature)
            and feature.feature_id in self._features
            and self._features[feature.feature_id] is feature
        ):
            return None
        self._validate_new_feature(feature)
        generated_id = feature.feature_id is None
        feature_id = (
            self._make_next_feature_id(feature.feature_type)
            if generated_id
            else feature.feature_id
        )
        self._validate_feature_id(feature_id)
        if feature_id in self._features:
            raise ValueError(f"Feature ID '{feature_id}' is already registered.")

        atom_indices = feature.atom_indices
        if (
            self._molsys is not None
            and feature.atom_labels is not None
            and atom_indices is None
        ):
            previous_topography = feature._topography
            feature._topography = self
            try:
                atom_indices = feature._get_atom_indices_from_atom_labels()
            finally:
                feature._topography = previous_topography

        feature._set_registered_feature_id(feature_id)
        feature.atom_indices = atom_indices
        feature._topography = self
        self._features[feature_id] = feature
        self._add_to_indexes(feature)
        self._children_of[feature_id] = set()
        self._parents_of[feature_id] = set()
        if spatial_support is not None:
            self._spatial_supports[feature_id] = spatial_support
        return feature_id if generated_id else None

    def replace_feature(
        self, feature_id: FeatureID, feature: BaseFeature
    ) -> BaseFeature:
        """Atomically replace a feature while preserving compatible relations."""
        self._validate_feature_id(feature_id)
        if feature_id not in self._features:
            raise KeyError(feature_id)
        self._validate_new_feature(feature, allowed_id=feature_id)
        if feature.feature_id != feature_id:
            raise ValueError('Replacement feature_id must match the registered ID.')
        previous = self._features[feature_id]
        if feature is previous:
            return previous
        if self.get_part_of_relations(feature_id):
            raise ValueError(
                'Remove the dependent chamber before replacing an endpoint.'
            )
        if feature.feature_type == 'chamber':
            raise ValueError('Register chambers through their certified channel.')
        if isinstance(feature, Interface):
            raise ValueError('Register a projected interface through its association.')
        if isinstance(feature, Protrusion):
            raise ValueError('Register a protrusion through its captured dry relief.')
        for child_id in self._children_of[feature_id]:
            _validate_child_parent_compat(self._features[child_id], feature)
        for parent_id in self._parents_of[feature_id]:
            _validate_child_parent_compat(feature, self._features[parent_id])
        self._remove_from_indexes(previous)
        self._features[feature_id] = feature
        self._spatial_supports.pop(feature_id, None)
        self._interface_patches.pop(feature_id, None)
        self._dry_reliefs.pop(feature_id, None)
        self._wet_wall_contacts.pop(feature_id, None)
        feature._topography = self
        self._add_to_indexes(feature)
        previous._topography = None
        self._sync_feature_relation_sets()
        return previous

    def rename_feature(self, feature_id: FeatureID, new_feature_id: FeatureID) -> None:
        """Atomically rename a feature and all registry-owned relations."""
        self._validate_feature_id(feature_id)
        self._validate_feature_id(new_feature_id)
        if feature_id not in self._features:
            raise KeyError(feature_id)
        if new_feature_id in self._features:
            raise ValueError(f"Feature ID '{new_feature_id}' is already registered.")
        if feature_id == new_feature_id:
            return
        feature = self._features[feature_id]
        self._features = {
            (new_feature_id if key == feature_id else key): value
            for key, value in self._features.items()
        }
        if feature_id in self._spatial_supports:
            self._spatial_supports[new_feature_id] = self._spatial_supports.pop(
                feature_id
            )
        if feature_id in self._interface_patches:
            self._interface_patches[new_feature_id] = self._interface_patches.pop(
                feature_id
            )
        if feature_id in self._dry_reliefs:
            self._dry_reliefs[new_feature_id] = self._dry_reliefs.pop(feature_id)
        if feature_id in self._wet_wall_contacts:
            self._wet_wall_contacts[new_feature_id] = tuple(
                relation._renamed(new_feature_id)
                for relation in self._wet_wall_contacts.pop(feature_id)
            )
        self._part_of = {
            (new_feature_id if key == feature_id else key): relation._renamed(
                feature_id, new_feature_id
            )
            for key, relation in self._part_of.items()
        }
        for ids in (
            *self._by_dimensionality.values(),
            *self._by_shape.values(),
            *self._by_type.values(),
        ):
            if feature_id in ids:
                ids.remove(feature_id)
                ids.add(new_feature_id)
        self._children_of = self._renamed_relation_map(
            self._children_of, feature_id, new_feature_id
        )
        self._parents_of = self._renamed_relation_map(
            self._parents_of, feature_id, new_feature_id
        )
        feature._set_registered_feature_id(new_feature_id)
        self._sync_feature_relation_sets()

    def remove_feature(self, feature_id: FeatureID) -> BaseFeature:
        """Atomically remove a feature and all registry-owned relations."""
        self._validate_feature_id(feature_id)
        if feature_id not in self._features:
            raise KeyError(feature_id)
        if any(
            r.child_id != feature_id for r in self.get_part_of_relations(feature_id)
        ):
            raise ValueError(
                'Remove the dependent chamber before removing an endpoint.'
            )
        self._part_of.pop(feature_id, None)
        feature = self._features.pop(feature_id)
        self._spatial_supports.pop(feature_id, None)
        self._interface_patches.pop(feature_id, None)
        self._dry_reliefs.pop(feature_id, None)
        self._wet_wall_contacts.pop(feature_id, None)
        self._remove_from_indexes(feature)
        self._children_of.pop(feature_id, None)
        self._parents_of.pop(feature_id, None)
        for ids in self._children_of.values():
            ids.discard(feature_id)
        for ids in self._parents_of.values():
            ids.discard(feature_id)
        feature._topography = None
        self._sync_feature_relation_sets()
        return feature

    @staticmethod
    def _renamed_relation_map(relations, old_id, new_id):
        return {
            (new_id if key == old_id else key): {
                new_id if value == old_id else value for value in values
            }
            for key, values in relations.items()
        }

    def _sync_feature_relation_sets(self) -> None:
        for feature in self._features.values():
            if hasattr(feature, 'surfaces'):
                feature.surfaces = set()
            if hasattr(feature, 'boundaries'):
                feature.boundaries = set()
            if hasattr(feature, 'points'):
                feature.points = set()
        for parent_id, child_ids in self._children_of.items():
            parent = self._features[parent_id]
            for child_id in child_ids:
                child = self._features[child_id]
                # Connections have already passed the dimensionality contract.
                # These casts describe the concrete relation methods without
                # imposing a new runtime class restriction on custom features.
                cast(Feature0D | Feature1D, child)._add_surface_id(parent_id)
                if child.dimensionality == 0:
                    cast(Feature2D, parent)._add_point_id(child_id)
                elif child.dimensionality == 1:
                    cast(Feature2D, parent)._add_boundary_id(child_id)

    def add_new_feature(
        self,
        feature_type: str,
        feature_id: FeatureID | None = None,
        atom_indices: list[int] | None = None,
        atom_labels: list[str] | None = None,
        atom_label_format: str | None = None,
        **kwargs,
    ) -> FeatureID | None:
        """Create a feature of the given type and add it to the topography.

        Parameters
        ----------
        feature_type : str
            Name of the feature type, e.g. "Pocket", "Void", "Mouth".
        atom_indices : list[int], optional
            Atom indices associated to this feature, if relevant.
        **kwargs
            Extra arguments specific to the concrete feature class.

        Returns
        -------
        str or None
            The generated feature ID, or None when an explicit ID was supplied.
            Retrieve the registered instance with ``topography[feature_id]``.
        """
        feature_class = _FEATURE_TYPE_REGISTRY.get(feature_type.lower())
        if feature_class is None:
            raise ValueError(f'Unknown feature_type {feature_type!r}')
        if feature_class is Chamber:
            raise ValueError('Register chambers through their certified channel.')
        if feature_class is Interface:
            raise ValueError('Register a projected interface through its association.')
        if feature_class is Protrusion:
            raise ValueError('Register a protrusion through its captured dry relief.')

        new_feature_id = False
        if feature_id is None:
            feature_id = self._make_next_feature_id(feature_type)
            new_feature_id = True

        new_feature = feature_class(
            feature_id=feature_id,
            atom_indices=atom_indices,
            atom_labels=atom_labels,
            atom_label_format=atom_label_format,
            **kwargs,
        )

        self.add_feature(new_feature)

        if new_feature_id:
            return feature_id
        else:
            return None

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    # public: connect_features
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

    def connect_features(
        self,
        child_feature_or_id: FeatureID | BaseFeature,
        parent_feature_or_id: FeatureID | BaseFeature,
    ) -> None:
        """Atomically connect a child feature to a parent feature."""
        if not isinstance(child_feature_or_id, (str, BaseFeature)):
            raise TypeError('child_feature_or_id must be a feature ID or BaseFeature')
        if not isinstance(parent_feature_or_id, (str, BaseFeature)):
            raise TypeError('parent_feature_or_id must be a feature ID or BaseFeature')

        child, child_needs_add = self._resolve_feature_for_connection(
            child_feature_or_id, 'Child'
        )
        parent, parent_needs_add = self._resolve_feature_for_connection(
            parent_feature_or_id, 'Parent'
        )
        _validate_child_parent_compat(child, parent)

        added_ids = []
        try:
            if child_needs_add:
                self.add_feature(child)
                added_ids.append(child.feature_id)
            if parent_needs_add:
                self.add_feature(parent)
                added_ids.append(parent.feature_id)
        except Exception:
            for added_id in reversed(added_ids):
                self.remove_feature(added_id)
            raise

        child_id = child.feature_id
        parent_id = parent.feature_id
        self._children_of[parent_id].add(child_id)
        self._parents_of[child_id].add(parent_id)
        self._sync_feature_relation_sets()

    def _resolve_feature_for_connection(self, value, role):
        if isinstance(value, str):
            if value not in self._features:
                raise ValueError(
                    f"{role} feature with id '{value}' is not in the topography."
                )
            return self._features[value], False
        self._validate_new_feature(
            value,
            allowed_id=value.feature_id if value.feature_id in self._features else None,
        )
        if value.feature_id in self._features:
            if self._features[value.feature_id] is not value:
                raise ValueError(
                    f"Feature ID '{value.feature_id}' is already registered."
                )
            return value, False
        return value, True

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    # public: lookups
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

    @overload
    def get_features(
        self,
        *,
        by: str | None = None,
        value: str | int | list[str] | tuple[str, ...] | set[str] | None = None,
        grouped_by: None = None,
        as_feature_ids: Literal[False] = False,
    ) -> set[BaseFeature]: ...

    @overload
    def get_features(
        self,
        *,
        by: str | None = None,
        value: str | int | list[str] | tuple[str, ...] | set[str] | None = None,
        grouped_by: None = None,
        as_feature_ids: Literal[True],
    ) -> set[FeatureID]: ...

    @overload
    def get_features(
        self,
        *,
        by: str | None = None,
        value: str | int | list[str] | tuple[str, ...] | set[str] | None = None,
        grouped_by: str,
        as_feature_ids: Literal[False] = False,
    ) -> dict[str | int, set[BaseFeature]]: ...

    @overload
    def get_features(
        self,
        *,
        by: str | None = None,
        value: str | int | list[str] | tuple[str, ...] | set[str] | None = None,
        grouped_by: str,
        as_feature_ids: Literal[True],
    ) -> dict[str | int, set[FeatureID]]: ...

    @overload
    def get_features(
        self,
        *,
        by: str | None = None,
        value: str | int | list[str] | tuple[str, ...] | set[str] | None = None,
        grouped_by: str | None = None,
        as_feature_ids: bool = False,
    ) -> (
        set[BaseFeature]
        | set[FeatureID]
        | dict[str | int, set[BaseFeature]]
        | dict[str | int, set[FeatureID]]
    ): ...

    def get_features(
        self,
        *,
        by: str | None = None,
        value: str | int | list[str] | tuple[str, ...] | set[str] | None = None,
        grouped_by: str | None = None,
        as_feature_ids: bool = False,
    ) -> (
        set[BaseFeature]
        | set[FeatureID]
        | dict[str | int, set[BaseFeature]]
        | dict[str | int, set[FeatureID]]
    ):
        """Return matching features or IDs, optionally grouped into sets.

        Parameters
        ----------
        by : {"id", "type", "shape", "dimensionality", None}
            Filter criterion. None selects every registered feature.
        value : str, int, list of str, tuple of str or set of str, optional
            Feature type, shape, dimensionality or ID to match. ID filtering
            also accepts a list, tuple or set of IDs; unknown IDs are omitted.
        grouped_by : {"type", "shape", "dimensionality", None}
            Group criterion. Dimensionality keys are integers; type and shape
            keys are strings.
        as_feature_ids : bool
            Return IDs instead of the registered feature objects.

        Returns
        -------
        set or dict of sets
            A set of matching objects or IDs, or a dictionary of such sets when
            grouped. Sets are newly constructed; feature objects retain their
            identity in this registry. Their iteration order is unspecified.

        Raises
        ------
        ValueError
            For an unknown filter criterion, or an unknown grouping criterion
            when there are matching features to group.
        TypeError
            If a type, shape or dimensionality lookup uses an unhashable value.

        Examples
        --------
        >>> from topomt import Topography
        >>> topo = Topography()
        >>> topo.add_new_feature('pocket')
        'POC-1'
        >>> topo.get_features(by='type', value='pocket', as_feature_ids=True)
        {'POC-1'}
        >>> topo.get_features(grouped_by='dimensionality', as_feature_ids=True)
        {2: {'POC-1'}}
        """
        # Describe each index's key domain without changing dict.get semantics:
        # nonmatching hashable keys miss; unhashable values still raise TypeError.
        if by is None:
            feature_ids = set(self._features.keys())

        elif by == 'type':
            feature_ids = set(self._by_type.get(cast(FeatureType, value), ()))

        elif by == 'shape':
            feature_ids = set(self._by_shape.get(cast(ShapeType, value), ()))

        elif by == 'dimensionality':
            feature_ids = set(self._by_dimensionality.get(cast(int, value), ()))

        elif by == 'id':
            feature_ids = set()
            if isinstance(value, str):
                if value in self._features:
                    feature_ids.add(value)
            elif isinstance(value, (list, tuple, set)):
                for fid in value:
                    if fid in self._features:
                        feature_ids.add(fid)
            else:
                feature_ids = set()
        else:
            raise ValueError(f"Unknown 'by' criterion: {by!r}")

        if grouped_by is None:
            if as_feature_ids:
                return feature_ids
            else:
                return {self._features[fid] for fid in feature_ids}

        grouped_ids: dict[str | int, set[FeatureID]] = {}
        for fid in feature_ids:
            feat = self._features[fid]
            if grouped_by == 'type':
                key = feat.feature_type
            elif grouped_by == 'shape':
                key = feat.shape_type
            elif grouped_by == 'dimensionality':
                key = feat.dimensionality
            else:
                raise ValueError(f"Unknown 'grouped_by' criterion: {grouped_by!r}")

            grouped_ids.setdefault(key, set()).add(fid)

        if as_feature_ids:
            return grouped_ids
        return {
            key: {self._features[fid] for fid in members}
            for key, members in grouped_ids.items()
        }

    def get_feature_by_id(self, feature_id: FeatureID) -> BaseFeature:
        if feature_id not in self._features:
            raise ValueError(
                f"Feature with id '{feature_id}' is not in the topography."
            )
        else:
            return self._features[feature_id]

    def get_feature_spatial_support(
        self, feature_id: FeatureID
    ) -> SpatialSupport | UnavailableSpatialSupport:
        """Read a registered finding's captured spatial reference.

        Parameters
        ----------
        feature_id : str
            Current display ID in this Topography.

        Returns
        -------
        SpatialSupport or UnavailableSpatialSupport
            Immutable support at its original query, or the reason a reference
            is unavailable. Geometry measures remain separate operations.

        Raises
        ------
        KeyError
            If the feature is absent from this registry.
        TypeError or ValueError
            If the supplied ID is not a nonempty string.

        Examples
        --------
        >>> from topomt import Topography
        >>> topo = Topography()
        >>> site = topo.add_new_feature('pocket')
        >>> topo.get_feature_spatial_support(site).reason
        'not_captured'
        """
        self._validate_feature_id(feature_id)
        if feature_id not in self._features:
            raise KeyError(feature_id)
        if feature_id in self._spatial_supports:
            return self._spatial_supports[feature_id]
        return UnavailableSpatialSupport(reason='not_captured')

    def get_part_of_relations(self, feature_id: FeatureID) -> tuple[PartOf, ...]:
        """Read certified containment involving a registered feature.

        Parameters
        ----------
        feature_id : str
            ID of a chamber, parent channel, or the original Mouth in the
            containment evidence.

        Returns
        -------
        tuple of PartOf
            Immutable, directed child-to-parent records in parent and axial
            order. Each record has one or two oriented ``portals``. Interior
            rooms have no original Mouth. Use ``children_of`` for boundary links.

        Raises
        ------
        KeyError
            If the feature is absent from this registry.
        """
        self._validate_feature_id(feature_id)
        if feature_id not in self._features:
            raise KeyError(feature_id)
        relations = (
            r
            for r in self._part_of.values()
            if feature_id in (r.child_id, r.parent_id, r.mouth_id)
        )
        return tuple(
            sorted(relations, key=lambda r: (r.parent_id, r._axial_order, r.child_id))
        )

    def declare_interface(self, selection_a: str, selection_b: str) -> str:
        """Declare an association between two captured molecular selections.

        Parameters
        ----------
        selection_a, selection_b : str
            MolSysMT expressions evaluated on the retained selected frame.
            Both selections must be nonempty and disjoint.

        Returns
        -------
        str
            Association ID. Repeating the same resolved endpoints reuses it.

        Raises
        ------
        ValueError
            The input has no captured molecular frame or invalid endpoints.

        Examples
        --------
        >>> association = topo.declare_interface('chain_id == "A"', 'chain_id == "B"')  # doctest: +SKIP
        """
        from topomt.dfnd.identity import _digest

        context = self.input_context
        if context is None or context.structure_index is None:
            raise ValueError(
                'An interface declaration requires a captured molecular frame.'
            )
        selections = (selection_a, selection_b)
        if not all(isinstance(s, str) and s.strip() for s in selections):
            raise ValueError(
                'Participant selections must be nonempty MolSysMT expressions.'
            )
        system = context.recover_molecular_system()
        a, b = sorted(
            (
                InterfaceParticipant(
                    selection,
                    tuple(
                        sorted(
                            int(context.atom_indices[i])
                            for i in msm.select(system, selection=selection)
                        )
                    ),
                )
                for selection in selections
            ),
            key=lambda p: p.atom_indices,
        )
        if (
            not a.atom_indices
            or not b.atom_indices
            or set(a.atom_indices) & set(b.atom_indices)
        ):
            raise ValueError('Interface participants must be nonempty and disjoint.')
        key = _digest(
            'interface-association',
            (
                context.source_id,
                context.structure_index,
                a.atom_indices,
                b.atom_indices,
            ),
        )
        self._interface_associations.setdefault(
            key,
            InterfaceAssociation(
                key, context.source_id, context.structure_index, (a, b)
            ),
        )
        return key

    def get_interface_association(self, association_id: str) -> InterfaceAssociation:
        """Return the immutable declaration for an association ID.

        Raises
        ------
        KeyError
            The association is absent from this registry.
        """
        return self._interface_associations[association_id]

    def remove_interface_association(self, association_id: str) -> InterfaceAssociation:
        """Remove an association after all its registered patches are removed.

        Raises
        ------
        KeyError
            The association is absent from this registry.
        ValueError
            One or more registered patches depend on the association.
        """
        association = self.get_interface_association(association_id)
        if any(
            p.association_id == association_id for p in self._interface_patches.values()
        ):
            raise ValueError(
                'Remove the registered interface patches before removing their association.'
            )
        del self._interface_associations[association_id]
        return association

    def _interface_subfootprints(
        self, association: InterfaceAssociation, selections: Iterable[str] | None
    ) -> SubfootprintGroups:
        if selections is None:
            return ()
        if isinstance(selections, str):
            raise ValueError(
                'Supply subfootprints as a collection of MolSysMT selections.'
            )
        context = self.input_context
        if context is None:
            raise ValueError('Subfootprints require a captured molecular frame.')
        system = context.recover_molecular_system()
        endpoints = [set(p.atom_indices) for p in association.participants]
        groups: list[list[tuple[int, ...]]] = [[], []]
        used: set[int] = set()
        for selection in selections:
            if not isinstance(selection, str) or not selection.strip():
                raise ValueError('Subfootprints must be nonempty MolSysMT selections.')
            group = {
                int(context.atom_indices[i])
                for i in msm.select(system, selection=selection)
            }
            owners = [i for i, atoms in enumerate(endpoints) if group <= atoms]
            if not group or len(owners) != 1 or used.intersection(group):
                raise ValueError(
                    'Subfootprint atom selections must be disjoint within their declared participants.'
                )
            groups[owners[0]].append(tuple(sorted(group)))
            used.update(group)
        if used != set().union(*endpoints):
            raise ValueError(
                'Subfootprint selections must cover both declared participants.'
            )
        return tuple(tuple(sorted(group)) for group in groups)

    def evaluate_projected_interface(
        self,
        association_id: str,
        *,
        maximum_gap: Any,
        axis: Literal['x', 'y', 'z'] | None = None,
        normal: Iterable[float | Fraction] | None = None,
        subfootprints: Iterable[str] | None = None,
    ) -> ProjectedInterfaceAssessment:
        """Evaluate the projected overlap of two planar participant footprints.

        Parameters
        ----------
        association_id : str
            Declared association. Each participant supplies coplanar centers
            with a two-dimensional convex hull.
        axis : {'x', 'y', 'z'}, optional
            Cartesian normal to both participant planes.
        normal : iterable of real, optional
            Three finite components in the captured frame. Supply either
            this vector or the named axis. Sign and scale do not affect
            the projection.
        maximum_gap : length quantity
            Inclusive limit on the perpendicular separation of the planes.
        subfootprints : iterable of str, optional
            MolSysMT selections that partition the declared participant atoms.
            Each participant then uses the union of its convex subfootprints.
            Omit to use one convex envelope per participant.

        Returns
        -------
        ProjectedInterfaceAssessment
            Projected parts, exact squared gap and area, and original dry
            supports. Irrational lengths and areas have approximate values in nm
            and nm² alongside the exact squared measures.
            Only an accepted positive area includes a spatial support.
            The patch must be supported by carriers in one dry bank from
            positive-area shared faces. Atoms outside the two footprints
            can contribute to the mesh. Positive-area wet carriers yield
            ``wet_carrier`` and no admitted support.

        Raises
        ------
        KeyError
            The association is absent from this registry.
        ValueError
            The capture or argument does not meet the operation's contract.
        ArithmeticError
            The original dry sections do not recover the projected support.

        Examples
        --------
        >>> patch = topo.evaluate_projected_interface(association, axis='x', maximum_gap=gap)  # doctest: +SKIP
        """
        from topomt.dfnd.projected_interface import _projected_interface

        association = self.get_interface_association(association_id)
        if not puw.is_quantity(maximum_gap):
            raise ValueError('The maximum gap requires a length quantity.')
        gap = digest_dfnd_length(maximum_gap, 'maximum_gap')
        data = getattr(self, 'dfnd', None)
        if data is None:
            raise ValueError(
                'Projected interface evaluation requires a captured DFND result.'
            )
        return _projected_interface(
            data,
            association,
            axis,
            normal,
            Fraction(float(puw.get_value(gap, to_unit='nm'))),
            self._interface_subfootprints(association, subfootprints),
        )

    def register_projected_interface(
        self,
        association_id: str,
        *,
        maximum_gap: Any,
        axis: Literal['x', 'y', 'z'] | None = None,
        normal: Iterable[float | Fraction] | None = None,
        subfootprints: Iterable[str] | None = None,
    ) -> FeatureID:
        """Register a positive-area projected interface for a declaration.

        Parameters
        ----------
        association_id : str
            Declared association, evaluated in the current captured DFND result.
        axis : {'x', 'y', 'z'}, optional
            Cartesian normal to both participant planes.
        normal : iterable of real, optional
            Normal vector in the captured frame, as an alternative to axis.
        maximum_gap : length quantity
            Inclusive limit on their perpendicular separation.
        subfootprints : iterable of str, optional
            MolSysMT selections defining the convex parts of each participant.

        Returns
        -------
        str
            Interface feature ID. A registration on the same support is reused.

        Raises
        ------
        ValueError
            The current assessment has no admitted projected support.

        Examples
        --------
        >>> feature_id = topo.register_projected_interface(association, axis='x', maximum_gap=gap)  # doctest: +SKIP
        """
        patch = self.evaluate_projected_interface(
            association_id,
            axis=axis,
            normal=normal,
            maximum_gap=maximum_gap,
            subfootprints=subfootprints,
        )
        if patch.support is None:
            raise ValueError(
                f'Cannot register the projected interface ({patch.status}).'
            )
        for feature_id, current in self._interface_patches.items():
            if current.support == patch.support:
                return feature_id
        association = self.get_interface_association(association_id)
        feature_id = self._make_next_feature_id('interface')
        interface = Interface(
            feature_id=feature_id,
            source_id=patch.support.key,
            atom_indices=sorted(
                i for p in association.participants for i in p.atom_indices
            ),
        )
        self._add_feature(interface, patch.support)
        self._interface_patches[feature_id] = patch
        return feature_id

    def get_feature_interface_patch(
        self, feature_id: FeatureID
    ) -> ProjectedInterfaceAssessment:
        """Read the saved projected patch by the current interface feature ID.

        Raises
        ------
        KeyError
            The registry has no projected patch for this ID.
        """
        return self._interface_patches[feature_id]

    def get_interface_realization(self, feature_id: FeatureID) -> InterfaceRealization:
        """Read the typed relation from a registered interface to its association.

        Parameters
        ----------
        feature_id : str
            Current feature ID of an explicitly registered interface.

        Returns
        -------
        InterfaceRealization
            The feature, participant association and admitted patch evidence.

        Raises
        ------
        KeyError
            The feature has no admitted projected patch.
        """
        patch = self.get_feature_interface_patch(feature_id)
        return InterfaceRealization(
            feature_id, self.get_interface_association(patch.association_id), patch
        )

    def get_interface_realizations(
        self, association_id: str
    ) -> tuple[InterfaceRealization, ...]:
        """Read the realized features of a declared association.

        Parameters
        ----------
        association_id : str
            Declaration in this captured registry.

        Returns
        -------
        tuple of InterfaceRealization
            Relations in feature registration order, or an empty tuple for
            a declaration that has no admitted patch.

        Raises
        ------
        KeyError
            The association is absent from this registry.
        """
        self.get_interface_association(association_id)
        return tuple(
            self.get_interface_realization(feature_id)
            for feature_id, patch in self._interface_patches.items()
            if patch.association_id == association_id
        )

    def discover_dry_reliefs(
        self, *, axis: Literal['x', 'y', 'z']
    ) -> DryReliefDiscovery:
        """Find and qualify candidates on one oriented side of the center hull.

        Parameters
        ----------
        axis : {'x', 'y', 'z'}
            Positive viewing direction in the captured Cartesian frame.

        Returns
        -------
        DryReliefDiscovery
            Proposed source atom groups, their exact captured assessments,
            and any positive-volume overlaps between measured candidates.
            Registration is available separately for a selected group.

        Raises
        ------
        ValueError
            The captured query, direction, or retained reference hull is invalid.

        Examples
        --------
        >>> discovery = topo.discover_dry_reliefs(axis='z')  # doctest: +SKIP
        """
        from topomt.dfnd.dry_relief import _discover_dry_reliefs

        if axis not in ('x', 'y', 'z'):
            raise ValueError("The relief axis must be 'x', 'y' or 'z'.")
        data = getattr(self, 'dfnd', None)
        if data is None or self.input_context is None:
            raise ValueError('Dry relief discovery requires a captured DFND result.')
        return _discover_dry_reliefs(data, axis)

    def evaluate_dry_relief(
        self,
        atom_indices: Iterable[int],
        *,
        axis: Literal['x', 'y', 'z'],
        hypotheses: tuple[Iterable[int], Iterable[int]] | None = None,
    ) -> DryReliefAssessment:
        """Measure the dry center-hull relief of a supplied group.

        Parameters
        ----------
        atom_indices : iterable of int
            Distinct original indices of the selected raised atoms.
        axis : {'x', 'y', 'z'}
            Positive direction in the captured Cartesian frame.
        hypotheses : pair of iterables of int, optional
            Two distinct strict subsets to evaluate independently. Their
            supports may overlap or leave part of the group unassigned.

        Returns
        -------
        DryReliefAssessment
            Exact extent in nm³ and clipped carriers on the dry mesh, when
            admitted. All positive-volume carriers of the relief must lie
            in one dry bank under positive-area adjacency. A carrier with
            wet regions gives ``wet_carrier`` and no admitted support.

        Raises
        ------
        ValueError
            The capture, indices, or proposed reference hull are invalid.
        ArithmeticError
            The clipping result fails a volume conservation check.

        Examples
        --------
        >>> report = topo.evaluate_dry_relief([14, 15], axis='z')  # doctest: +SKIP
        """
        from topomt.dfnd.dry_relief import _dry_relief

        if axis not in ('x', 'y', 'z'):
            raise ValueError("The relief axis must be 'x', 'y' or 'z'.")
        data = getattr(self, 'dfnd', None)
        context = self.input_context
        if data is None or context is None:
            raise ValueError('Dry relief evaluation requires a captured DFND result.')

        def checked(indices: Iterable[int]) -> tuple[int, ...]:
            requested = tuple(indices)
            if any(
                isinstance(i, bool) or not isinstance(i, Integral) for i in requested
            ):
                raise ValueError('Dry relief requires integer source atom indices.')
            canonical = tuple(sorted(map(int, requested)))
            if not canonical or len(set(canonical)) != len(canonical):
                raise ValueError('Dry relief requires distinct source atom indices.')
            context.local_atom_indices(list(canonical), source_id=context.source_id)
            return canonical

        group = checked(atom_indices)
        alternatives = None
        if hypotheses is not None:
            if len(hypotheses) != 2:
                raise ValueError('Supply exactly two relief hypotheses.')
            first, second = sorted(checked(ids) for ids in hypotheses)
            if first == second or not all(
                set(ids) < set(group) for ids in (first, second)
            ):
                raise ValueError(
                    'Relief hypotheses must be distinct strict subsets of the group.'
                )
            alternatives = (first, second)
        return _dry_relief(data, group, axis, alternatives)

    def register_dry_relief(
        self,
        atom_indices: Iterable[int],
        *,
        axis: Literal['x', 'y', 'z'],
        hypotheses: tuple[Iterable[int], Iterable[int]] | None = None,
    ) -> FeatureID:
        """Register a certified whole-group dry relief as a protrusion.

        Parameters
        ----------
        atom_indices : iterable of int
            Original indices of the selected raised atoms.
        axis : {'x', 'y', 'z'}
            Positive direction in the captured Cartesian frame.
        hypotheses : pair of iterables of int, optional
            Independent subset hypotheses to store with the common support.

        Returns
        -------
        str
            Feature ID. Repeating the same registration returns the existing ID.

        Raises
        ------
        ValueError
            The group lacks admitted support or that support was registered
            with different hypotheses.

        Examples
        --------
        >>> feature_id = topo.register_dry_relief([14, 15], axis='z')  # doctest: +SKIP
        """
        report = self.evaluate_dry_relief(
            atom_indices, axis=axis, hypotheses=hypotheses
        )
        if report.support is None:
            raise ValueError(f'Cannot register the dry relief ({report.status}).')
        for feature_id, current in self._dry_reliefs.items():
            if current.support == report.support:
                if current.partition != report.partition:
                    raise ValueError(
                        'This dry relief is already registered with different hypotheses.'
                    )
                return feature_id
        feature_id = self._make_next_feature_id('protrusion')
        feature = Protrusion(
            feature_id=feature_id,
            source_id=report.support.key,
            atom_indices=list(report.atom_indices),
        )
        self._add_feature(feature, report.support)
        self._dry_reliefs[feature_id] = report
        return feature_id

    def get_feature_dry_relief(self, feature_id: FeatureID) -> DryReliefAssessment:
        """Read the saved dry relief and subset hypotheses by feature ID.

        Parameters
        ----------
        feature_id : str
            Current ID of the registered protrusion.

        Returns
        -------
        DryReliefAssessment
            Captured measurement, dry carriers, and optional hypotheses.

        Raises
        ------
        KeyError
            The registry has no dry relief record for the ID.
        """
        return self._dry_reliefs[feature_id]

    @_passage_arguments
    def get_boundary_passage(
        self,
        side_a: Iterable[int],
        side_b: Iterable[int],
        *,
        by: Literal['atom', 'patch'] = 'atom',
    ) -> BoundaryPassage:
        """Test for a probe path between two boundary portions inside the hull.

        Parameters
        ----------
        side_a, side_b : iterable of int
            Two groups of original atom indices or free hull patch IDs.
            The selected patches must be disjoint. Empty groups are allowed.
        by : {'atom', 'patch'}, default 'atom'
            An atom group selects all free patches on hull triangles with
            all three vertices in that group. Patch IDs select whole free
            portions of those triangles in this specific query.

        Returns
        -------
        BoundaryPassage
            ``connected`` means a common finite component, ``separate``
            means two occupied sides without one, and ``empty_side``
            means at least one side has no selected free patch. ``sides``
            follows the input order. ``component_ids`` lists common owners.
            ``components`` describes all owners on either side, including
            unregistered ones. Other openings touch neither selection.
            Other patches can belong to a selected opening.

        Raises
        ------
        ArgumentError
            Invalid selection mode or malformed integer groups.
        ValueError
            Missing or inconsistent strict DFND shared-face support,
            unknown indices, interior patches or overlapping patch sets.

        Examples
        --------
        Select the two terminal rings of the thin tube in BenchLab.

        >>> result = topo.get_boundary_passage(range(7), range(35, 42))  # doctest: +SKIP
        >>> result['status']  # doctest: +SKIP
        'connected'
        """
        from topomt.dfnd.boundary_passage import _boundary_passage

        return _boundary_passage(self, side_a, side_b, by)

    @_point_passage_arguments
    def get_point_passage(
        self,
        start: Any,
        end: Any,
        *,
        blocked_patch_ids: Iterable[int] = (),
        blocked_seam_ids: Iterable[int] = (),
        backend: Literal['auto', 'python', 'rust'] = 'auto',
    ) -> PointPassage:
        """Test whether two probe centers communicate inside the finite hull.

        Parameters
        ----------
        start, end : length quantities
            Two Cartesian triples in the captured DFND frame.
        blocked_patch_ids : iterable of int, optional
            Virtually block every crossing using these internal face patches.
        blocked_seam_ids : iterable of int, optional
            Virtually block individual crossings on overlapping triangles.
            All IDs must belong to this query and the endpoints' component.
        backend : {'auto', 'python', 'rust'}, default 'auto'
            Backend for locating the two positions.

        Returns
        -------
        PointPassage
            ``connected`` includes one surviving path with the fewest region
            crossings. ``cut`` means the requested blocks broke the original
            path and all alternatives. ``separate`` means different original
            components. ``unassigned`` means at least one point has no owner.
            Only a common original component supports a cut experiment.
            Endpoint records describe the original graph. ``from_start``
            and ``from_end`` describe reach after the trial. The experiment
            leaves the graph, geometry and feature registry intact.

        Raises
        ------
        ArgumentError
            Invalid coordinates, ID groups or backend.
        ValueError
            Missing or inconsistent strict shared-face support, or a cut
            outside the common component or touching an endpoint patch.
        ImportError
            The requested Rust backend is unavailable.

        Examples
        --------
        Use two points along the axis of the 1.4 Å thin tube.

        >>> from topomt import pyunitwizard as puw
        >>> a = puw.quantity([0, 0, -6.5], 'angstroms')
        >>> b = puw.quantity([0, 0, 6.5], 'angstroms')
        >>> topo.get_point_passage(a, b)['status']  # doctest: +SKIP
        'connected'
        """
        from topomt.dfnd.point_passage import _point_passage

        return _point_passage(
            self, start, end, blocked_patch_ids, blocked_seam_ids, backend
        )

    @_access_arguments
    def get_probe_access_profile(
        self,
        position: Any,
        *,
        probe_radii: Optional[Any] = None,
        backend: Literal['auto', 'python', 'rust'] = 'auto',
    ) -> ProbeAccessProfile:
        """Follow a fixed probe center and its routes to any hull opening.

        Parameters
        ----------
        position : length quantity
            Three Cartesian coordinates in the captured DFND frame.
        probe_radii : length quantity, optional
            Vector of distinct nonnegative radii. By default inspect the
            captured radius alone. Each additional radius uses one worker
            and the same mesh, atomic radii and reporting policy.
        backend : {'auto', 'python', 'rust'}, default 'auto'
            Backend for point location and new strict queries.

        Returns
        -------
        ProbeAccessProfile
            Samples in increasing radius order. Each reports fit, exterior
            access and the owner in that query. Only IDs with
            ``from_capture=True`` refer to this registry. An empty openings
            table means enclosure. A missing table means no assignment.
            ``escape`` brackets closure between an open sample and a larger
            enclosed sample. ``fit_limit_interval`` bounds the signed
            clearance at the point. When available, ``enclosed_interval``
            gives a conservative range of radii [start, stop) over which
            this position stays free and enclosed. All length outputs use nm.

        Raises
        ------
        ArgumentError
            The position, probe radii or backend are invalid.
        ValueError
            The captured strict ``shared_faces`` support is missing,
            inconsistent or violates free-set nesting.
        ImportError
            The requested Rust backend is unavailable.

        Examples
        --------
        >>> from topomt import pyunitwizard as puw
        >>> x = puw.quantity([0, 0, 0], 'nm')
        >>> radii = puw.quantity([1.4, 3.0, 5.0], 'angstroms')
        >>> view = topo.get_probe_access_profile(x, probe_radii=radii)  # doctest: +SKIP
        >>> [s['access'] for s in view['samples']]  # doctest: +SKIP
        """
        from topomt.dfnd.probe_access import _probe_access_profile

        return _probe_access_profile(self, position, probe_radii, backend)

    def get_center_volume_balance(self) -> CenterVolumeBalance:
        """Measure how much probe-center space communicates with the exterior.

        Use a captured DFND result with ``connectivity_policy='shared_faces'``.
        The calculation covers the atomic-center hull at the original probe
        radius and includes components hidden by the reporting cutoff.

        Returns
        -------
        CenterVolumeBalance
            The total ``fit`` volume is partitioned into ``ocean`` (connected
            to a physical hull opening) and ``enclosed``. Each record carries
            volume and outward interval in nm³. An empty class is exact zero.
            A bounded volume has a positive interval at most 1e-12 nm³ wide.
            An unresolved volume has no estimate. The ``components`` table
            maps native IDs to their contribution and current feature ID,
            if registered. Each component counts once regardless of mouths.

        Raises
        ------
        ValueError
            The captured support, ownership or reporting records are invalid.
        ArithmeticError
            Integration contradicts the captured wet support.

        Examples
        --------
        >>> view = topo.get_center_volume_balance()  # doctest: +SKIP
        >>> view['ocean']['volume'], view['enclosed']['volume']  # doctest: +SKIP
        """
        from topomt.dfnd.volume_balance import _volume_balance

        return _volume_balance(getattr(self, 'dfnd', None), self)

    def get_feature_center_volume(
        self, feature_id: FeatureID, *, include_centroid: bool = False
    ) -> FeatureCenterVolume:
        """Measure the volume where a probe center can reside in one DFND feature.

        Parameters
        ----------
        feature_id : str
            Registered pocket, channel, void or percolating parent ID from
            a DFND calculation with ``connectivity_policy='shared_faces'``.
        include_centroid : bool, default False
            Also integrate the first moments of the allowed center positions.

        Returns
        -------
        FeatureCenterVolume
            Total and local region volumes with outward intervals in nm³.
            The center stays within the hull of the selected atomic centers.
            Enclosed regions count. Shared tetrahedra contribute only their
            part belonging to this parent. A bounded interval is positive
            and at most 1e-12 nm³ wide. Otherwise the status is unresolved
            and the volume is None. Witnesses are rational strings in nm.

            When requested, ``centroid`` includes the volume mean, its bounds
            and the location of the entire coordinate enclosure. Only
            ``location='free'`` confirms fit in this parent. A blocked mean
            can still have bounded coordinates. Insufficient numerical
            precision gives no coordinates. The separate ``witness`` is a
            free position from the lowest local region ID, in rational nm.

        Raises
        ------
        TypeError
            The centroid option is not a boolean.
        ValueError
            The strict parent or its region support is missing or inconsistent.
        ArithmeticError
            The power cells fail to cover a carrier or contradict a wet region.

        Examples
        --------
        >>> result = topo.get_feature_center_volume('POC-1')  # doctest: +SKIP
        >>> result['volume'], result['interval']  # doctest: +SKIP
        >>> result = topo.get_feature_center_volume('VOI-1', include_centroid=True)  # doctest: +SKIP
        >>> result['centroid']['location']  # doctest: +SKIP
        """
        if not isinstance(include_centroid, bool):
            raise TypeError('include_centroid must be a boolean')
        feature = self.get_feature_by_id(feature_id)
        from topomt.dfnd.feature_volume import _feature_volume

        return _feature_volume(
            getattr(self, 'dfnd', None), feature, include_centroid=include_centroid
        )

    def get_feature_axial_throat(self, feature_id: FeatureID) -> FeatureAxialThroat:
        """Locate a clearance bottleneck on the chord between two DFND openings.

        Parameters
        ----------
        feature_id : str
            Registered parent from a captured shared-face DFND calculation.

        Returns
        -------
        FeatureAxialThroat
            Verified opening endpoints, their sources, the axial minimum
            and its candidate limiting atoms. The comparison radius is halfway
            between the minimum's upper bound and the lower clearance bound at
            the less open endpoint.
            Inner and outer segments bound the connected interval around the
            minimum that would block this comparison probe on the chord.
            Position strings are exact received-frame coordinates in nm.
            Nonlocated results report a reason and any axial alternatives.

        Raises
        ------
        ValueError
            The feature and captured strict support do not match.

        Examples
        --------
        >>> trial = topo.get_feature_axial_throat('CHA-1')  # doctest: +SKIP
        >>> trial['status'], trial['throat']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_axial_throat import _feature_axial_throat

        return _feature_axial_throat(
            getattr(self, 'dfnd', None), self.get_feature_by_id(feature_id)
        )

    def get_feature_route_clearance(
        self, feature_id: FeatureID, route: Any
    ) -> FeatureRouteClearance:
        """Measure the minimum all-atom clearance along a supplied polyline.

        Parameters
        ----------
        feature_id : str
            Registered parent from a captured shared-face DFND calculation.
        route : length quantity
            Two or more Cartesian positions in the captured frame, in
            traversal order.

        Returns
        -------
        FeatureRouteClearance
            Bounds on the probe radius that fits along this route. Successful
            measurements include every compatible limiting position and its
            candidate atoms, with terminal positions flagged separately.
            Positions use exact rational nm. A route parameter of 2.5 is
            halfway from vertex 2 to vertex 3, starting at vertex 0.

        Raises
        ------
        ValueError
            Invalid positions or a parent that lacks compatible strict support.

        Examples
        --------
        >>> result = topo.get_feature_route_clearance('CHA-1', path)  # doctest: +SKIP
        >>> result['capacity_interval']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_route_clearance import (
            _feature_route_clearance,
            _positions,
        )

        return _feature_route_clearance(
            getattr(self, 'dfnd', None),
            self.get_feature_by_id(feature_id),
            _positions(route),
        )

    @_route_access_arguments
    def get_feature_route_profile(
        self, feature_id: FeatureID, route: Any, *, objective: str
    ) -> FeatureRouteProfile:
        """Find which atoms limit local expansion along a supplied traversal.

        Parameters
        ----------
        feature_id : str
            Registered wet parent from a strict shared-face DFND capture.
        route : length quantity
            Ordered Cartesian positions in the captured frame, shape (N, 3).
        objective : str
            Purpose of the supplied traversal. This records the caller's
            choice without performing a path search.

        Returns
        -------
        FeatureRouteProfile
            Detached spans, stations and clearance. Reuse the profile for
            different atom labels. Check status before interpreting lengths.

        Raises
        ------
        ArgumentError
            Invalid positions, identifier or objective.
        ValueError
            Missing strict parent or inconsistent input mapping.

        Examples
        --------
        >>> profile = topo.get_feature_route_profile('CHA-1', path, objective='axis')  # doctest: +SKIP
        >>> profile.status, profile.spans  # doctest: +SKIP
        """
        from topomt.dfnd.route_profile import _prepare

        return _prepare(self, feature_id, route, objective)

    @_route_access_arguments
    def get_feature_route_access(
        self,
        feature_id: FeatureID,
        route: Any,
        *,
        intervals: Iterable[tuple[int, float | Fraction, float | Fraction]]
        | None = None,
        include_boundary: bool = False,
        backend: Literal['auto', 'python', 'rust'] = 'auto',
    ) -> FeatureRouteAccess:
        """Measure reachable hull openings across intervals of a supplied route.

        Parameters
        ----------
        feature_id : str
            Registered wet parent from a captured shared-face DFND result.
        route : length quantity
            Two or more Cartesian positions forming a polyline.
        intervals : iterable of triples, optional
            Zero-based segment index followed by increasing lower and upper
            fractions in [0, 1]. The two interval endpoints define transverse
            slab caps. Omit to read one full interval per segment.
        include_boundary : bool, default=False
            Measure the curved wall by atom and structural shores by bank
            on each selected connected slab piece.
        backend : {'auto', 'python', 'rust'}, default 'auto'
            Strict support and point-location backend.

        Returns
        -------
        FeatureRouteAccess
            Arc positions, original hull openings and cap contacts for the
            connected slab piece traversed by each checked interval. Lengths
            are bounds on the unions along the route for each observation.
            ``unresolved`` includes intervals that lack an interior station.
            Access applies at the reported slab scale. Overlapping slabs
            can establish different outcomes on the same part of a route.

        Raises
        ------
        ArgumentError
            Invalid coordinates, interval bounds or options.
        ValueError
            An interval refers to an absent segment, or the feature has no
            compatible capture.

        Examples
        --------
        >>> profile = topo.get_feature_route_access('CHA-1', route)  # doctest: +SKIP
        >>> profile['intervals'][0]['openings']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_route_access import _feature_route_access

        return _feature_route_access(
            self,
            self.get_feature_by_id(feature_id),
            route,
            intervals,
            backend,
            include_boundary,
        )

    @_section_exit_arguments
    def get_feature_section_exits(
        self,
        feature_id: FeatureID,
        sections: Iterable[tuple[Any, Iterable[float]]],
        *,
        terminal_sides: tuple[Iterable[int], Iterable[int]] | None = None,
        backend: Literal['auto', 'python', 'rust'] = 'auto',
    ) -> FeatureSectionExits:
        """Test four straight exits in each specified transverse plane.

        Parameters
        ----------
        feature_id : str
            Registered wet parent from a captured shared-face DFND result.
        sections : iterable of pairs
            Each pair is an interior Cartesian position with length units
            and a nonzero Cartesian normal in the captured frame. Use a
            local route direction as the normal when studying a route.
        terminal_sides : pair of iterables of int, optional
            Two disjoint, nonempty sets of this parent's free hull patch IDs.
            Each set describes a terminal portion of the hull. A single
            opening can contain patches from both sets.
        backend : {'auto', 'python', 'rust'}, default 'auto'
            Strict point-location backend for associating stations and exits.

        Returns
        -------
        FeatureSectionExits
            The original openings, any finite terminal passage, and each
            tested direction and first hull point in rational nm. A clear
            direction supplies the actual exit patches and their roles.
            An unresolved station calls for further evidence about
            lateral escape or enclosure.

        Raises
        ------
        ArgumentError
            A station, terminal selection or backend fails the input contract.
        ValueError
            The feature has no compatible capture or a terminal patch
            belongs to another part of the result.

        Examples
        --------
        >>> evidence = topo.get_feature_section_exits('CHA-1', [(position, (1, 0, 0))])  # doctest: +SKIP
        >>> evidence['stations'][0]['rays']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_section_exits import _feature_section_exits

        return _feature_section_exits(
            self, self.get_feature_by_id(feature_id), sections, terminal_sides, backend
        )

    @_section_access_arguments
    def get_feature_section_access(
        self,
        feature_id: FeatureID,
        position: Any,
        normal: Iterable[float],
        *,
        slab_limits: tuple[Any, Any] | None = None,
        include_boundary: bool = False,
        backend: Literal['auto', 'python', 'rust'] = 'auto',
    ) -> FeatureSectionAccess:
        """Find original hull openings reachable within one section or slab.

        Parameters
        ----------
        feature_id : str
            Registered wet parent from a captured shared-face DFND result.
        position : length quantity
            Free interior station in the captured frame.
        normal : iterable of float
            Nonzero Cartesian normal of the section or the two slab caps.
        slab_limits : pair of length quantities, optional
            Two Cartesian points whose projections onto the normal bracket
            the station strictly. They define the parallel caps. Omit the
            limits to restrict motion to the station plane.
        include_boundary : bool, default=False
            Measure the selected slab piece's curved wall and its
            structural shores. Requires explicit slab limits. Each
            shore belongs to a dry bank and faces a wet tetrahedron
            containing a free center of the selected piece.
        backend : {'auto', 'python', 'rust'}, default 'auto'
            Strict support and point-location backend.

        Returns
        -------
        FeatureSectionAccess
            Connected pieces within the requested window and their original
            opening witnesses. The status refers to the piece containing
            the station. Virtual cap contacts are recorded separately.
            Witnesses use exact rational nm. A requested slab boundary
            includes areas in nm², original atom indices and bank IDs.

        Raises
        ------
        ArgumentError
            A position, normal, limit pair or backend is invalid.
        ValueError
            The feature has no compatible capture or the limits do not
            straddle the station plane.

        Examples
        --------
        >>> result = topo.get_feature_section_access('CHA-1', station, (1, 0, 0))  # doctest: +SKIP
        >>> result['pieces'][result['selected_piece_id']]['openings']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_section_access import _feature_section_access

        return _feature_section_access(
            self,
            self.get_feature_by_id(feature_id),
            position,
            normal,
            slab_limits,
            backend,
            include_boundary,
        )

    @_section_arguments
    def get_feature_section_partition(
        self,
        feature_id: FeatureID,
        position: Any,
        normal: Iterable[float],
        *,
        include_volumes: bool = False,
        include_portal_area: bool = False,
    ) -> FeatureSectionPartition:
        """Check what disconnects when one free patch of a plane is blocked.

        Parameters
        ----------
        feature_id : str
            Registered parent from a captured shared-face DFND calculation.
        position : length quantity
            One free interior position on the plane in the captured frame.
        normal : iterable of float
            Nonzero Cartesian normal. Its length is immaterial.
        include_volumes : bool, default=False
            Integrate each clipped part and its original wet-region fractions.
        include_portal_area : bool, default=False
            Measure the connected free patch containing the station. Other
            crossings of the same plane remain separate.

        Returns
        -------
        FeatureSectionPartition
            Original openings on each spatial part and all connections through
            the plane. The selected free patch is omitted from the bypass
            calculation. An inaccessible station reports unavailability.
            When requested, only the selected portal has an `area_interval`
            in square length units. Use it for comparisons if `area_status`
            is `'bounded'`. An `'unresolved'` interval retains its bounds.

        Raises
        ------
        ArgumentError
            Invalid feature identifier, coordinates, normal or measurement flag.
        ValueError
            The parent lacks compatible captured support.
        ArithmeticError
            Clipped connectivity, ownership, area or volume cannot be reconciled.

        Examples
        --------
        >>> cut = topo.get_feature_section_partition('CHA-1', station, (1, 0, 0))  # doctest: +SKIP
        >>> cut['status'], cut['remaining_components']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_section_partition import _feature_section_partition

        return _feature_section_partition(
            getattr(self, 'dfnd', None),
            self.get_feature_by_id(feature_id),
            position,
            normal,
            include_volumes,
            include_portal_area=include_portal_area,
        )

    @_section_arguments
    def get_feature_joint_partition(
        self,
        feature_id: FeatureID,
        sections: Iterable[tuple[Any, Iterable[float]]],
        *,
        include_volumes: bool = False,
    ) -> FeatureJointPartition:
        """Block several selected planar patches in the same finite parent.

        Parameters
        ----------
        feature_id : str
            Registered parent from a captured strict shared-face DFND result.
        sections : iterable of pairs
            Each pair gives a length-bearing interior position and a nonzero
            Cartesian normal. A position selects the complete free patch of
            its plane, including fragments cut by the other planes.
        include_volumes : bool, default=False
            Measure the sectors and surviving components, with bounds for
            each contribution from an original wet region.

        Returns
        -------
        FeatureJointPartition
            Plane arrangement, blocked patches, original opening incidence,
            and connected components that survive the simultaneous cut.
            Unavailable stations are identified by their input indices.

        Raises
        ------
        ArgumentError
            Invalid parent identifier, section or measurement option.
        ValueError
            The parent lacks compatible captured support.
        ArithmeticError
            Geometry, connectivity or original ownership cannot be reconciled.

        Examples
        --------
        >>> result = topo.get_feature_joint_partition('CHA-1', sections)  # doctest: +SKIP
        >>> result['remaining_components']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_joint_partition import _feature_joint_partition

        return _feature_joint_partition(
            getattr(self, 'dfnd', None),
            self.get_feature_by_id(feature_id),
            sections,
            include_volumes,
        )

    def get_feature_shape_extents(
        self,
        feature_id: FeatureID,
        sections: Iterable[tuple[Any, Iterable[float]]],
        shape_parts: Mapping[str, Iterable[int]],
        spatial_support: SpatialSupport,
        partition_key: str,
    ) -> FeatureShapeExtents:
        """Measure declared local shape extents and retain ambiguous volume.

        Parameters
        ----------
        feature_id : str
            Current identifier of the captured wet parent.
        sections : iterable of pairs
            Sections of the original `get_feature_joint_partition` query.
        shape_parts : mapping
            Map the supplied local labels `cleft` and `groove` to part IDs
            from that query. Omitted IDs remain unassigned. IDs claimed by
            both labels contribute once to the competing volume.
        spatial_support : SpatialSupport
            The parent's spatial reference when the observations were made.
        partition_key : str
            Key of the measured arrangement used to select the parts.

        Returns
        -------
        FeatureShapeExtents
            Exclusive observations, competing support and unassigned support,
            each with volume, initial opening IDs and atoms supporting the
            original intersected wet regions. The caller supplies the labels.

        Raises
        ------
        ValueError
            The spatial support, measured partition or part IDs differ from
            the declared evidence.

        Examples
        --------
        >>> support = topo.get_feature_spatial_support('POC-1')  # doctest: +SKIP
        >>> cut = topo.get_feature_joint_partition('POC-1', sections)  # doctest: +SKIP
        >>> evidence = {'groove': [1]}  # doctest: +SKIP
        >>> result = topo.get_feature_shape_extents('POC-1', sections, evidence, support, cut['partition_key'])  # doctest: +SKIP
        """
        from topomt.dfnd.feature_shape_extent import _shape_extents, _shape_part_ids

        current = self.get_feature_spatial_support(feature_id)
        if (
            not isinstance(current, SpatialSupport)
            or current.kind != 'probe_center_region'
            or current != spatial_support
        ):
            raise ValueError('Shape evidence belongs to a different captured support')
        selected = _shape_part_ids(shape_parts)
        report = self.get_feature_joint_partition(
            feature_id, sections, include_volumes=True
        )
        if (
            report['status'] == 'unavailable'
            or not partition_key
            or report['partition_key'] != partition_key
        ):
            raise ValueError('Shape evidence belongs to a different measured partition')
        extents = _shape_extents(
            report, getattr(self, 'dfnd').dfn.region_graph, selected
        )
        return {
            'feature_id': feature_id,
            'spatial_support': current,
            'partition_key': partition_key,
            'observations': extents['observations'],
            'unassigned': extents['unassigned'],
            'competing': extents['competing'],
            'source_attribution': report['source_attribution'],
            'scientific_attribution': report['scientific_attribution'],
        }

    def get_feature_junction_candidates(
        self, feature_id: FeatureID
    ) -> FeatureJunctionCandidates:
        """Compare candidate junctions in a parent with three or four openings.

        Parameters
        ----------
        feature_id : str
            Registered parent from a captured shared-face DFND calculation.

        Returns
        -------
        FeatureJunctionCandidates
            Candidate bands and the residual arms and corridors at each
            graph width. Opening records include registered mouths where
            available. Region witnesses are exact rational coordinates in
            nm. Different junction counts, arm groups or connecting corridors
            produce an ambiguous topology. The candidate extent uses whole
            graph regions and can vary within one topology.

        Raises
        ------
        ValueError
            The feature and captured strict support do not match.

        Examples
        --------
        >>> result = topo.get_feature_junction_candidates('CHA-1')  # doctest: +SKIP
        >>> result['topologies']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_junctions import _feature_junction_candidates

        return _feature_junction_candidates(self, self.get_feature_by_id(feature_id))

    @_section_arguments
    def evaluate_feature_junction(
        self,
        feature_id: FeatureID,
        center: Any,
        alternatives: Mapping[str, Iterable[tuple[Any, Iterable[float]]]],
        *,
        include_volumes: bool = False,
    ) -> FeatureJunctionEvaluation:
        """Evaluate proposed physical extents on a strict channel with three mouths.

        Parameters
        ----------
        feature_id : str
            Parent Channel from a captured shared-face DFND calculation.
        center : length quantity
            Proposed interior center in the captured Cartesian frame.
        alternatives : mapping
            Names associated with triples of planar sections. Each section is
            a pair of a length-bearing position and a nonzero Cartesian normal.
            The position selects the connected free patch of the plane.
        include_volumes : bool, default=False
            Integrate the volume of each clipped piece and its original
            wet-region contributions.

        Returns
        -------
        FeatureJunctionEvaluation
            A section triple qualifies when one mouthless piece contains the
            center and touches three separate single-mouth arms directly.
            Distinct supports retain a common extent, a possible extent and
            their difference. Part and portal IDs refer to this evaluation.
            Optional closed volume bounds use cubic nanometers.

        Raises
        ------
        ArgumentError
            Invalid feature identifier, quantity, section or option.
        ValueError
            The feature does not match the captured strict component.
        ArithmeticError
            Clipped topology or the volume balance cannot be reconciled.

        Examples
        --------
        >>> result = topo.evaluate_feature_junction('CHA-1', center, {'near': cuts})  # doctest: +SKIP
        >>> result['common_extent_groups']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_junction_evaluation import _evaluate_feature_sections

        return _evaluate_feature_sections(
            self,
            self.get_feature_by_id(feature_id),
            center,
            alternatives,
            include_volumes,
        )

    @_section_arguments
    def evaluate_feature_chamber(
        self,
        feature_id: FeatureID,
        center: Any,
        window_alternatives: Mapping[str, Iterable[tuple[Any, Iterable[float]]]],
        *,
        include_volumes: bool = False,
    ) -> FeatureChamberEvaluation:
        """Compare proposed chamber boundaries on a captured DFND Channel.

        Parameters
        ----------
        feature_id : str
            Strict shared-face DFND Channel with two or more original openings.
        center : length quantity
            Proposed free interior point in the captured Cartesian frame.
        window_alternatives : mapping
            Names associated with proposed sets of windows. Each window is a
            length-bearing position and nonzero Cartesian normal. The position
            selects the connected free patch of the plane.
        include_volumes : bool, default=False
            Integrate the optional volume bounds in cubic nanometers.

        Returns
        -------
        FeatureChamberEvaluation
            An alternative qualifies when the center lies in the unique
            mouthless piece directly connected across blocked patches to all
            original single-mouth arms. The result gives each supported
            extent, their intersection, their union and the disputed pieces.
            The extents refer to the supplied windows and stay on the parent
            feature.

        Raises
        ------
        ArgumentError
            Invalid feature identifier, position, window or measurement option.
        ValueError
            The feature does not match the captured strict component.
        ArithmeticError
            Clipped topology or volume balance cannot be reconciled.

        Examples
        --------
        >>> result = topo.evaluate_feature_chamber('CHA-1', center, {'inner': cuts})  # doctest: +SKIP
        >>> result['common_extent_groups']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_junction_evaluation import _evaluate_feature_sections

        return _evaluate_feature_sections(
            self,
            self.get_feature_by_id(feature_id),
            center,
            window_alternatives,
            include_volumes,
            chamber=True,
        )

    @_section_arguments
    def get_feature_channel_motifs(
        self, feature_id: FeatureID, *, include_volumes: bool = False
    ) -> FeatureChannelMotifs:
        """Infer checked spatial motifs on a captured strict DFND Channel.

        Parameters
        ----------
        feature_id : str
            Registered Channel in the captured frame at its original probe.
        include_volumes : bool, default=False
            Integrate clipped wet pieces and return their bounded volumes.

        Returns
        -------
        FeatureChannelMotifs
            Supported motifs, original mouth records and evidence for the
            cut alternatives. Positions are in the captured Cartesian
            frame. A result can be unresolved or unavailable with a reason.

        Raises
        ------
        ArgumentError
            An argument fails its public input contract.
        ValueError
            The feature's support has diverged from the captured parent.
        ArithmeticError
            The strict geometry or volume balance cannot be reconciled.

        Examples
        --------
        >>> result = topo.get_feature_channel_motifs('CHA-1')  # doctest: +SKIP
        >>> result['motifs']  # doctest: +SKIP
        """
        from topomt.dfnd.channel_motifs import _channel_motifs

        return _channel_motifs(
            self, self.get_feature_by_id(feature_id), include_volumes
        )

    def get_feature_face_contacts(self, feature_id: FeatureID) -> FeatureFaceContacts:
        """Trace a strict DFND parent to its carrier faces and free passages.

        Parameters
        ----------
        feature_id : str
            Registered pocket, channel, void or percolating feature ID from
            a DFND calculation with ``connectivity_policy='shared_faces'``.

        Returns
        -------
        FeatureFaceContacts
            Detached polygons incident on this parent's carriers and the
            cells on their sides. Each polygon counts all free passages in
            ``n_passages``. Its ``passages`` list includes only those owned by
            this parent, with the registered mouth ID where applicable.
            Blockage concerns the whole polygon across all owners. Vertices
            and free witnesses are rational strings in nm.

        Raises
        ------
        ValueError
            The strict parent, its openings or the underlying support is
            missing or inconsistent.

        Examples
        --------
        >>> view = topo.get_feature_face_contacts('POC-1')  # doctest: +SKIP
        >>> sum(len(p['passages']) for p in view['pieces'].values())  # doctest: +SKIP
        """
        feature = self.get_feature_by_id(feature_id)
        from topomt.dfnd.face_contacts import _face_contacts

        return _face_contacts(getattr(self, 'dfnd', None), self, feature)

    def get_feature_local_beaches(
        self,
        feature_id: FeatureID,
        *,
        piece_id: int | None = None,
        region_id: int | None = None,
        max_cuts: int = 8,
    ) -> FeatureLocalBeaches:
        """Test where a probe can reach through a wet–dry face from next door.

        Parameters
        ----------
        feature_id : str
            Registered DFND parent from a positive-radius shared_faces query.
        piece_id : int, optional
            Restrict to one shore from get_feature_face_contacts.
        region_id : int, optional
            Restrict to one incident local region of this parent.
        max_cuts : int, default 8
            Additional support planes per power cell, from 0 through 16.

        Returns
        -------
        FeatureLocalBeaches
            The shores table maps face piece IDs to polygons and their
            regions. A reached region gives three rational nm points for
            the center, beach and dry interior. Threshold, excluded and
            gap give distance lower bounds. Unresolved leaves the decision
            open. An empty table means there are no matching shores.
            A local exclusion leaves reach from other carriers open.

        Raises
        ------
        ValueError
            The support, selection, probe or cut budget is invalid.
        ArithmeticError
            The power cells fail to partition a wet tetrahedron.

        Examples
        --------
        >>> view = topo.get_feature_local_beaches('CHA-1')  # doctest: +SKIP
        >>> len(view['shores'])  # doctest: +SKIP
        """
        feature = self.get_feature_by_id(feature_id)
        from topomt.dfnd.feature_beaches import _local_beaches

        return _local_beaches(
            getattr(self, 'dfnd', None),
            self,
            feature,
            piece_id=piece_id,
            region_id=region_id,
            max_cuts=max_cuts,
        )

    def register_wet_wall_contact(
        self,
        feature_id: FeatureID,
        *,
        piece_id: int,
        region_id: int,
        max_cuts: int = 8,
    ) -> WetWallContact:
        """Register the reach of a selected incident wet region onto a shore.

        Parameters
        ----------
        feature_id : str
            Registered parent from a strict DFND query with positive-area
            dry adjacency.
        piece_id : int
            Wet–dry piece from ``get_feature_face_contacts``.
        region_id : int
            Incident region of this feature on the selected piece.
        max_cuts : int, default 8
            Additional support planes per power cell, from 0 through 16.

        Returns
        -------
        WetWallContact
            The captured wet support, disk inside the reached portion of
            the shore and incidence on a dry bank. An existing registration
            of the same piece and region is returned directly.

        Raises
        ------
        KeyError
            The feature is absent from this registry.
        ValueError
            The capture or selection is invalid, or local reach is not certified.
        ArithmeticError
            The power cells fail to partition the wet carrier.

        Examples
        --------
        >>> contact = topo.register_wet_wall_contact(  # doctest: +SKIP
        ...     'POC-1', piece_id=piece, region_id=region)
        """
        if type(piece_id) is not int or type(region_id) is not int:
            raise ValueError('Expected integer shore piece and region IDs')
        if type(max_cuts) is not int or not 0 <= max_cuts <= 16:
            raise ValueError('Expected an integer max_cuts from 0 through 16')
        feature_support = self.get_feature_spatial_support(feature_id)
        data = getattr(self, 'dfnd', None)
        if (
            not isinstance(feature_support, SpatialSupport)
            or feature_support.kind != 'probe_center_region'
            or data is None
        ):
            raise ValueError('Expected a captured DFND wet parent')
        if data.dfn.query.dry_adjacency != 'positive_area':
            raise ValueError(
                'Wet-wall registration requires positive_area dry adjacency'
            )
        contacts = self._wet_wall_contacts.get(feature_id, ())
        for contact in contacts:
            if (contact.piece_id, contact.region_id) == (piece_id, region_id):
                return contact

        from topomt.dfnd.wet_wall_contacts import _wet_wall_contact

        report = self.get_feature_local_beaches(
            feature_id, piece_id=piece_id, region_id=region_id, max_cuts=max_cuts
        )
        contact = _wet_wall_contact(data, feature_support, report, piece_id, region_id)
        self._wet_wall_contacts[feature_id] = (*contacts, contact)
        return contact

    def get_wet_wall_contacts(
        self, feature_id: FeatureID
    ) -> tuple[WetWallContact, ...]:
        """Read saved wet-wall relations for a registered feature.

        Parameters
        ----------
        feature_id : str
            Current feature ID in this registry.

        Returns
        -------
        tuple of WetWallContact
            The relations in registration order, or an empty tuple.

        Raises
        ------
        KeyError
            The feature is absent from this registry.
        """
        if feature_id not in self._features:
            raise KeyError(feature_id)
        return self._wet_wall_contacts.get(feature_id, ())

    def get_feature_shore_reach(
        self, feature_id: FeatureID, *, piece_id: int | None = None, max_cuts: int = 8
    ) -> FeatureShoreReach:
        """Test where the probe body reaches a shore from the whole feature.

        Parameters
        ----------
        feature_id : str
            Registered DFND parent from a positive-radius shared_faces query.
        piece_id : int, optional
            Restrict the targets to one shore from get_feature_face_contacts.
        max_cuts : int, default 8
            Additional support planes per power cell, from 0 through 16.

        Returns
        -------
        FeatureShoreReach
            Each shore keeps the incident region decisions and local_status.
            The remote decision considers the same parent's other wet
            tetrahedra, or is None if none exist. The overall status refers
            to their union. A witnessed overlap includes two centers and two
            shared points in rational nm. An unresolved overlap leaves open
            whether the placements share a patch. Use sources to map region
            IDs to carrier tetrahedra and source atoms.

        Raises
        ------
        ValueError
            The support, connectivity, selection, radius or budget is invalid.
        ArithmeticError
            The power cells fail to partition a wet tetrahedron.

        Examples
        --------
        >>> view = topo.get_feature_shore_reach('CHA-1')  # doctest: +SKIP
        >>> hits = [s for s in view['shores'].values() if s['status'] == 'reached']  # doctest: +SKIP
        """
        feature = self.get_feature_by_id(feature_id)
        from topomt.dfnd.feature_beaches import _shore_reach

        return _shore_reach(
            getattr(self, 'dfnd', None),
            self,
            feature,
            piece_id=piece_id,
            max_cuts=max_cuts,
        )

    @_shore_arguments
    def get_feature_shore_areas(
        self,
        feature_id: FeatureID,
        *,
        piece_id: int,
        depth: int = 12,
        source_depth: int = 0,
        max_width: Any = None,
    ) -> FeatureShoreAreas:
        """Bound the surface covered by the probe body on one wet–dry polygon.

        Parameters
        ----------
        feature_id : str
            Registered parent from a positive-radius shared_faces calculation.
        piece_id : int
            One incident shore in the feature's face contacts.
        depth : int, default 12
            Maximum bisections along each triangle branch, from 0 through 18.
        source_depth : int, default 0
            Additional bisections of possible center positions, from 0 through 6.
        max_width : area quantity, optional
            Requested maximum full interval width for each measurement.
            The depth budgets bound the work even if this precision is missed.

        Returns
        -------
        FeatureShoreAreas
            Outward intervals in nm² for the polygon, local and remote
            coverage, their union, overlap and exclusive parts. Without a width,
            only exact values have a point estimate. A missed request
            returns unresolved with the interval and no point estimate.

        Raises
        ------
        ArgumentError
            The selection arguments, depth limits or width are invalid.
        ValueError
            The feature, incident shore or captured support is invalid.
        ArithmeticError
            A power partition fails its geometric consistency check.

        Examples
        --------
        >>> areas = topo.get_feature_shore_areas('POC-1', piece_id=pid)  # doctest: +SKIP
        >>> lower, upper = areas['union']['interval']  # doctest: +SKIP
        """
        from topomt.dfnd.shore_areas import _feature_shore_areas

        return _feature_shore_areas(
            getattr(self, 'dfnd', None),
            self,
            self.get_feature_by_id(feature_id),
            piece_id,
            depth,
            source_depth,
            max_width,
        )

    @_shore_arguments
    def get_feature_shore_coverage(
        self,
        feature_id: FeatureID,
        *,
        depth: int = 12,
        refine_depth: int | None = None,
        source_depth: int = 0,
        max_width: Any = None,
    ) -> FeatureShoreCoverage:
        """Bound the area swept by the probe on all shores of a wet feature.

        Parameters
        ----------
        feature_id : str
            Registered parent from a positive-radius shared_faces calculation.
        depth : int, default 12
            Initial bisections per target triangle path, at most 18.
        refine_depth : int, optional
            Second depth between depth and 18. Revisit only polygons with
            undecided positive local, remote or shared coverage. The area
            width and exclusive parts do not trigger this second pass.
        source_depth : int, default 0
            Extra splits of possible center positions, from 0 through 6.
        max_width : area quantity, optional
            Maximum full width for each individual and aggregate interval.
            The work limits stay fixed even if the request is missed.

        Returns
        -------
        FeatureShoreCoverage
            Areas in nm² for the full set of incident wet–dry polygons
            and each entry in shores. Local centers lie in the polygon's
            wet neighbor. Remote centers lie elsewhere in this parent.
            The union counts their overlap once. The remote_only area
            measures what a local calculation misses. Check undecided
            for polygons whose union could still be zero or positive.
            Empty support has zero area. The refined list identifies
            polygons measured at the second depth.

        Raises
        ------
        ArgumentError
            The identifier, depth limits or area tolerance are invalid.
        ValueError
            The depth order, parent, mesh or source support is invalid.
        ArithmeticError
            A geometric partition fails its consistency check.

        Examples
        --------
        >>> row = topo.get_feature_shore_coverage('POC-1')  # doctest: +SKIP
        >>> covered = row['union']['interval']  # doctest: +SKIP
        >>> missed = row['remote_only']['interval']  # doctest: +SKIP
        """
        from topomt.dfnd.shore_areas import _feature_shore_coverage

        return _feature_shore_coverage(
            getattr(self, 'dfnd', None),
            self,
            self.get_feature_by_id(feature_id),
            depth,
            refine_depth,
            source_depth,
            max_width,
        )

    @_dry_sweep_arguments
    def get_feature_dry_sweep(
        self,
        feature_id: FeatureID,
        *,
        tetrahedron_id: int,
        depth: int = 12,
        source_depth: int = 0,
        max_width: Any = None,
    ) -> FeatureDrySweep:
        """Bound how much of one dry cell the probe body can reach.

        Parameters
        ----------
        feature_id : str
            Registered parent from a positive-radius shared_faces calculation.
        tetrahedron_id : int
            Dry cell in the full DFND face inventory. A shared shore is optional.
        depth : int, default 12
            Maximum bisections along each target branch, from 0 through 18.
        source_depth : int, default 0
            Additional splits of possible center positions, from 0 through 6.
        max_width : volume quantity, optional
            Maximum requested full interval width for each volume. The two
            depth limits bound the work independently of the requested width.

        Returns
        -------
        FeatureDrySweep
            Outward bounds in nm³ on the cell volume and the union swept
            from this parent. Each incident shore splits that same sweep by
            local and remote centers and reports their overlap. A missed
            width returns unresolved. Without a width only exact volumes
            have a point estimate.

        Raises
        ------
        ArgumentError
            The selection arguments, depth limits or width are invalid.
        ValueError
            The feature, dry cell or captured support is invalid.
        ArithmeticError
            A partition or volume bound fails its consistency check.

        Examples
        --------
        >>> cells = topo.dfnd.get_face_contacts()['cells']  # doctest: +SKIP
        >>> tid = next(i for i, c in cells.items() if c['state'] == 'dry')  # doctest: +SKIP
        >>> sweep = topo.get_feature_dry_sweep('POC-1', tetrahedron_id=tid)  # doctest: +SKIP
        >>> lower, upper = sweep['union']['interval']  # doctest: +SKIP
        """
        from topomt.dfnd.dry_sweep import _feature_dry_sweep

        return _feature_dry_sweep(
            getattr(self, 'dfnd', None),
            self,
            self.get_feature_by_id(feature_id),
            tetrahedron_id,
            depth,
            source_depth,
            max_width,
        )

    @_dry_sweep_arguments
    def get_feature_past_beach_volume(
        self,
        feature_id: FeatureID,
        *,
        depth: int = 12,
        source_depth: int = 0,
        max_steps: int = 250,
        max_width: Any = None,
    ) -> FeaturePastBeachVolume:
        """Bound the volume swept by a feature's probe in all dry cells.

        Parameters
        ----------
        feature_id : str
            Registered parent from a positive-radius shared_faces calculation.
        depth : int, default 12
            Maximum target depth, from 0 through 18. The initial survey
            uses at most three levels. Refinements add up to three levels.
        source_depth : int, default 0
            Additional splits of center enclosures, from 0 through 6.
        max_steps : int, default 250
            Maximum number of individual cell refinements after the survey.
        max_width : volume quantity, optional
            Maximum full width for the sum. By default use the smallest of
            one percent of dry volume, ten percent of the guaranteed sweep
            and one probe volume. An explicit width replaces this rule.

        Returns
        -------
        FeaturePastBeachVolume
            Dry volume in total and swept volume in union, with outward
            bounds in nm³. The union is unresolved if the budget falls
            short. Check undecided separately for cells whose reach remains
            unknown, even when the total meets its target. Subtotals divide
            cells by the presence of a shore with this parent.

        Raises
        ------
        ArgumentError
            The depth, step limit, width or feature identifier is invalid.
        ValueError
            The feature, captured mesh or component support is invalid.
        ArithmeticError
            A geometric check fails or refinements give disjoint bounds.

        Examples
        --------
        >>> row = topo.get_feature_past_beach_volume('POC-1')  # doctest: +SKIP
        >>> bounds = row['union']['interval']  # doctest: +SKIP
        >>> unknown_cells = row['undecided']  # doctest: +SKIP
        """
        from topomt.dfnd.past_beach import _feature_past_beach_volume

        return _feature_past_beach_volume(
            getattr(self, 'dfnd', None),
            self,
            self.get_feature_by_id(feature_id),
            depth,
            source_depth,
            max_steps,
            max_width,
        )

    @_dry_sweep_arguments
    def get_swept_volume(
        self,
        feature_ids: FeatureID
        | list[FeatureID]
        | tuple[FeatureID, ...]
        | set[FeatureID],
        *,
        depth: int = 9,
        source_depth: int = 0,
        max_width: Any = None,
    ) -> SweptVolume:
        """Bound the volume swept by selected probe bodies inside the hull.

        Parameters
        ----------
        feature_ids : str or list, tuple or set of str
            Distinct registered wet parents from one positive-radius
            shared_faces result. Only the selection supplies probe centers.
        depth : int, default 9
            Maximum target bisections per path, from 0 through 18.
        source_depth : int, default 0
            Additional splits of center enclosures, from 0 through 6.
        max_width : volume quantity, optional
            Test each interval against this full width after integration.
            This does not trigger refinement. Omit for bounds alone.

        Returns
        -------
        SweptVolume
            Outward bounds in nm³ for the hull, wet and dry subtotals and
            each solid cell. Compare the selected center volume with the
            union of swept bodies. Overlap counts space reached by at least
            two parents once. Each parent's exclusive and shared volumes
            refer only to the selection. A shared volume can occur even
            when the probe center cannot travel between the parents.

        Raises
        ------
        ArgumentError
            Invalid selection format, depth or volume tolerance.
        ValueError
            A feature, its support or the captured mesh is invalid.
        ArithmeticError
            Inconsistent geometric partition or volume bounds.

        Examples
        --------
        >>> row = topo.get_swept_volume(['POC-1', 'POC-2'])  # doctest: +SKIP
        >>> shared = row['overlap']['interval']  # doctest: +SKIP
        >>> dry = row['dry']['union']['interval']  # doctest: +SKIP
        """
        from topomt.dfnd.swept_volume import _swept_volume

        return _swept_volume(
            getattr(self, 'dfnd', None),
            self,
            [self.get_feature_by_id(fid) for fid in feature_ids],
            depth,
            source_depth,
            max_width,
        )

    def get_feature_opening_areas(self, feature_id: FeatureID) -> FeatureOpeningAreas:
        """Measure where the probe center can cross the atomic-center hull.

        Parameters
        ----------
        feature_id : str
            Registered pocket, channel, percolating feature or void from a
            DFND calculation with ``connectivity_policy='shared_faces'``.

        Returns
        -------
        FeatureOpeningAreas
            Total free area and outward intervals in nm², also given for
            each physical opening and each connected patch on a hull face.
            Each opening links to its mouth ID when one is registered.
            An enclosed parent has exact zero area. A positive interval
            at most 1e-12 nm² wide is bounded. Unresolved measurements
            retain their bounds and have no point estimate.

        Raises
        ------
        ValueError
            The strict parent, opening or patch support is inconsistent.
        ArithmeticError
            The planar cells fail to cover a face or contradict a free patch.

        Examples
        --------
        >>> view = topo.get_feature_opening_areas('CHA-1')  # doctest: +SKIP
        >>> view['area'], view['openings']  # doctest: +SKIP
        """
        feature = self.get_feature_by_id(feature_id)
        from topomt.dfnd.opening_areas import _feature_opening_areas

        return _feature_opening_areas(getattr(self, 'dfnd', None), self, feature)

    def get_feature_wall_areas(self, feature_id: FeatureID) -> FeatureWallAreas:
        """Measure the probe-center wall and corresponding atomic contact surface.

        Parameters
        ----------
        feature_id : str
            Registered wet parent or certified axial Chamber from a captured
            DFND calculation with ``connectivity_policy='shared_faces'``.

        Returns
        -------
        FeatureWallAreas
            The ``wall`` and ``contact`` records each include area, outward
            interval in nm² and status. Read them for the whole feature,
            by source index in ``atoms``, or for each entry in ``regions``.
            A bounded area has a positive interval at most 1e-12 nm² wide.
            An unresolved area has no estimate. Empty areas are exact zeros.
            Atom entries require a two-dimensional wall patch. A missing
            atom could still have a point or curve contact.
            For a Chamber, ``part_of`` identifies its cut and parent. Each
            original region ID contributes only on the chamber side.

        Raises
        ------
        ValueError
            The parent, atomic identity or captured wet support is invalid.
        ArithmeticError
            The partition or area contradicts the geometric support.

        Examples
        --------
        >>> view = topo.get_feature_wall_areas('POC-1')  # doctest: +SKIP
        >>> view['wall']['area'], view['contact']['area']  # doctest: +SKIP
        >>> sorted(view['atoms'])  # doctest: +SKIP
        """
        feature = self.get_feature_by_id(feature_id)
        from topomt.dfnd.wall_areas import _feature_wall_areas

        return _feature_wall_areas(self, feature)

    def get_feature_wall_profile(self, feature_id: FeatureID) -> FeatureWallProfile:
        """Measure a feature wall once for repeated composition queries.

        Parameters
        ----------
        feature_id : str
            Registered wet parent or certified axial chamber from DFND with
            shared-face connectivity.

        Returns
        -------
        FeatureWallProfile
            A detached profile of the captured geometry. Its composition
            method groups atom counts, center-wall areas and atomic contact
            areas by supplied labels without repeating the integration.

        Raises
        ------
        ValueError
            The source, feature or measured support is invalid.
        ArithmeticError
            The geometric partition or area is inconsistent.

        Examples
        --------
        >>> wall = topo.get_feature_wall_profile('CHM-1')  # doctest: +SKIP
        >>> labels = {i: 'A' if i < 4 else 'B' for i in wall.wall_atom_indices}  # doctest: +SKIP
        >>> row = wall.composition(labels, label_source='test')  # doctest: +SKIP
        >>> row['coverage']['wall']['value']  # doctest: +SKIP
        """
        return FeatureWallProfile(self, feature_id)

    @_composition_arguments
    def get_feature_wall_patches(
        self,
        feature_id: FeatureID,
        wall_atom_indices: Iterable[int] | None = None,
        *,
        source_id: str | None = None,
    ) -> FeatureWallPatches:
        """Find connected patches on the wall seen by the probe center.

        Parameters
        ----------
        feature_id : str
            Registered shared-face DFND wet parent or certified axial chamber.
        wall_atom_indices : iterable of int, optional
            Original atom indices to include. Omit to include every atom.
            Other atoms still obstruct the probe. An empty list selects nothing.
        source_id : str, optional
            Check the occurrence recorded with a saved selection.

        Returns
        -------
        FeatureWallPatches
            Connected patches, their atomic pieces, positive-length joins
            and both areas. A piece ID is local to this measurement.
            A free witness identifies its wet side, away from the surface.

        Raises
        ------
        ValueError
            The source, atom selection or feature support is incompatible.
        ArithmeticError
            An atomic piece has ambiguous geometric ownership.

        Examples
        --------
        >>> parts = topo.get_feature_wall_patches('CHM-1', [4, 5])  # doctest: +SKIP
        >>> [p['atom_indices'] for p in parts['patches']]  # doctest: +SKIP
        """
        from topomt.dfnd.wall_patches import _wall_patches

        return _wall_patches(
            self, self.get_feature_by_id(feature_id), wall_atom_indices, source_id
        )

    @_pose_arguments
    def evaluate_pose_reach(
        self,
        feature_ids: FeatureID
        | list[FeatureID]
        | tuple[FeatureID, ...]
        | set[FeatureID],
        pose_coordinates: Any,
        pose_radii: Any,
        *,
        pose_id: str,
        window: Any = None,
        source_depth: int = 0,
        max_unresolved_fraction: float = 1e-8,
        pose_atom_indices: Iterable[int] | None = None,
        pose_structure_index: int | None = None,
        participants: Mapping[str, Iterable[int]] | None = None,
        reference_atom_map: Mapping[int, int] | None = None,
        alignment: Literal['identity'] = 'identity',
        pbc: Literal[False] = False,
    ) -> PoseReachEvaluation:
        """Bound how much of a pose the selected parents' probe bodies reach.

        Parameters
        ----------
        feature_ids : str or list, tuple or set of str
            Distinct wet parents from one positive-radius shared_faces capture.
        pose_coordinates, pose_radii : quantities
            Aligned (N, 3) centers and N positive unexpanded radii.
        pose_id : str
            Name for this pose. Its numerical identity is recorded separately.
        window : length quantity, optional
            Lower and upper corners (2, 3) of a Cartesian box. Clip the
            reporting hull while keeping every selected probe center active.
        source_depth : int, default 0
            Extra splits of the source enclosures, from 0 through 6.
        max_unresolved_fraction : float, default 1e-8
            Test the common uncertainty against this fraction of the entire
            pose volume. This test does not trigger extra refinement.
        pose_atom_indices, pose_structure_index : optional
            Original participant indices in row order and participant frame.
        participants : mapping, optional
            Named groups covering all pose atoms. Groups may overlap.
        reference_atom_map : mapping, optional
            Verify coincident pose and reference atoms. Both sets of balls
            remain in the volume balance, including mapped clashes.
        alignment, pbc
            Only identity alignment and nonperiodic coordinates are supported.

        Returns
        -------
        PoseReachEvaluation
            Volume bounds for outside, clash, reached and unreached pose.
            Shared volume is included once in reached. Marginal hits can
            overlap. Sorted tuples in by_owner_set designate exact sets
            of covering parents. The empty tuple denotes unreached occupied
            space. With more than three parents, missing sets have bounds
            zero to unresolved_upper, shared across all uncertain classes.

        Raises
        ------
        ArgumentError
            Invalid pose, window, selection or precision request.
        ValueError
            Missing or incompatible strict support or atom correspondence.
        ArithmeticError
            Inconsistent volume partition or geometric bounds.

        Examples
        --------
        >>> row = topo.evaluate_pose_reach(  # doctest: +SKIP
        ...     ['POC-1', 'POC-2'], coordinates, radii, pose_id='fragment')
        >>> row['by_owner_set'][('POC-1',)]['interval']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_pose import _pose_input
        from topomt.dfnd.pose_reach import _evaluate_pose_reach

        pose = _pose_input(
            pose_coordinates,
            pose_radii,
            pose_id,
            pose_atom_indices,
            pose_structure_index,
            participants,
            reference_atom_map,
            alignment,
            pbc,
        )
        return _evaluate_pose_reach(
            self,
            [self.get_feature_by_id(fid) for fid in feature_ids],
            pose,
            window,
            source_depth,
            max_unresolved_fraction,
        )

    @_pose_arguments
    def get_feature_pose_evaluator(
        self,
        feature_id: FeatureID,
        *,
        include_occupancy: bool = True,
        allow_shared_carriers: bool = True,
    ) -> FeaturePoseEvaluator:
        """Prepare one historical reference for a series of aligned poses.

        Parameters
        ----------
        feature_id : str
            Strict DFND wet parent or registered axial chamber.
        include_occupancy : bool, default True
            Prepare reference volume bounds. Set False for contacts alone.
        allow_shared_carriers : bool, default True
            Allow a parent to include tetrahedra shared with another wet
            component. Chamber occupancy always requires exclusive carriers.

        Returns
        -------
        FeaturePoseEvaluator
            Reuses the captured wall and optional empty volume per tetrahedron.
            Prepare again for a changed reference, probe or feature.

        Raises
        ------
        ValueError
            The feature or occurrence disagrees with the capture.
        ArithmeticError
            Reference geometry cannot be reconciled with the measurement.

        Examples
        --------
        >>> reader = topo.get_feature_pose_evaluator('CHM-1')  # doctest: +SKIP
        >>> result = reader.evaluate(  # doctest: +SKIP
        ...     coordinates, radii, pose_id='pose-1', cutoff=cutoff)
        """
        from topomt.dfnd.feature_pose import _pose_evaluator

        return _pose_evaluator(
            self,
            self.get_feature_by_id(feature_id),
            include_occupancy,
            allow_shared_carriers,
        )

    @_pose_arguments
    def evaluate_feature_pose(
        self,
        feature_id: FeatureID,
        pose_coordinates: Any,
        pose_radii: Any,
        *,
        pose_id: str,
        cutoff: Any,
        pose_atom_indices: Iterable[int] | None = None,
        pose_structure_index: int | None = None,
        participants: Mapping[str, Iterable[int]] | None = None,
        reference_atom_map: Mapping[int, int] | None = None,
        include_occupancy: bool = True,
        allow_shared_carriers: bool = True,
        alignment: Literal['identity'] = 'identity',
        pbc: Literal[False] = False,
    ) -> FeaturePoseEvaluation:
        """Measure contacts and resident-region occupancy of a separate pose.

        Parameters
        ----------
        feature_id : str
            Strict DFND wet parent or registered axial chamber.
        pose_coordinates, pose_radii : quantities
            One (N, 3) array of aligned centers and N positive unexpanded
            van der Waals radii. The reference uses its captured atomic radii.
        pose_id : str
            User name for the pose. Its numerical identity is recorded separately.
        cutoff : quantity
            Inclusive length cutoff from positive-area wall atom centers.
        pose_atom_indices : iterable of int, optional
            Original participant indices in row order. Defaults to 0 through N-1.
        pose_structure_index : int, optional
            Original participant frame, if known.
        participants : mapping, optional
            Named, possibly overlapping groups covering all pose atoms.
        reference_atom_map : mapping, optional
            Pose indices identifying the same atoms in the captured reference.
            Mapped atoms must agree in position and radius. Exclude self-pairs.
        include_occupancy : bool, default True
            Request volume occupied by the union of pose balls.
        allow_shared_carriers : bool, default True
            Permit whole parent tetrahedra shared with another wet component.
            Set False to decline that volume while keeping the contacts.
            Chamber volumes always require exclusive parent carriers.
        alignment, pbc
            Only an identity alignment and nonperiodic coordinates are supported.

        Returns
        -------
        FeaturePoseEvaluation
            Historical inputs, atom pairs and bounds in nm³ and dimensionless
            fractions on resident tetrahedra outside reference atomic balls.
            An axial chamber uses only its side of the certified cut. Shared
            carriers prevent adding results across different wet components.

        Raises
        ------
        ValueError
            The pose or its atom correspondence disagrees with the support.
        ArithmeticError
            Geometry cannot be reconciled with the captured measurement.

        Examples
        --------
        >>> result = topo.evaluate_feature_pose(  # doctest: +SKIP
        ...     'POC-1', coordinates, radii, pose_id='A', cutoff=cutoff)
        >>> result['contacts']['pairs']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_pose import _evaluate_pose

        return _evaluate_pose(
            self,
            self.get_feature_by_id(feature_id),
            pose_coordinates,
            pose_radii,
            pose_id,
            cutoff,
            pose_atom_indices,
            pose_structure_index,
            participants,
            reference_atom_map,
            include_occupancy,
            allow_shared_carriers,
            alignment,
            pbc,
        )

    @_surface_arguments
    def get_feature_surface_passes(
        self,
        feature_id: FeatureID,
        wall_atom_indices: Iterable[int],
        *,
        layer_thickness: Any | None = None,
        backend: Literal['auto', 'python', 'rust'] = 'auto',
    ) -> FeatureSurfacePasses:
        """Check wall-height passes on a designated coplanar wall of a wet feature.

        Parameters
        ----------
        feature_id : str
            Registered wet parent from a captured shared-face calculation.
        wall_atom_indices : iterable of int
            Source indices of the atoms defining one exposed wall of an
            axis-aligned rectangular atomic-center hull. Select the wall
            whose surface continuity is being tested.
        layer_thickness : length quantity, optional
            Nonnegative extra dilation for the conservative separation test,
            with zero thickness used when omitted.
        backend : {'auto', 'python', 'rust'}, default 'auto'
            Strict point location backend for the lifted witnesses.

        Returns
        -------
        FeatureSurfacePasses
            On a supported continuous wall chart, the two lowest basins
            and all passes at their first height join. The frame gives the
            original axes for the chart and its inward normal. Wall heights
            and witness coordinates refer to the captured probe. For two
            separated banks, reports the closed-ball layer bound and the
            independent finite interior route. A common ball group leaves
            the layer bound unresolved. If the chart or witnesses cannot
            be qualified, the result includes the reason.

        Raises
        ------
        ArgumentError
            An argument fails its public contract.
        ValueError
            Invalid source atom indices or inconsistent captured support.
        ArithmeticError
            The wall geometry and the finite graph evidence disagree.

        Examples
        --------
        >>> view = topo.get_feature_surface_passes('POC-1', wall_indices)  # doctest: +SKIP
        >>> view['passes']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_surface_passes import _feature_surface_passes

        return _feature_surface_passes(
            self,
            self.get_feature_by_id(feature_id),
            wall_atom_indices,
            layer_thickness,
            backend,
        )

    @_layer_passage_arguments
    def get_feature_layer_passage(
        self,
        feature_id: FeatureID,
        normal: Iterable[int | float | Fraction],
        layers: Iterable[Iterable[Any]],
        *,
        lower_plane: Any | None = None,
        separators: Mapping[str, tuple[Any, Iterable[int | float | Fraction]]]
        | None = None,
        backend: Literal['auto', 'python', 'rust'] = 'auto',
    ) -> FeatureLayerPassage:
        """Test passage between anchors in parallel sections and capped volumes.

        Parameters
        ----------
        feature_id : str
            Registered wet feature from a captured shared-face calculation.
        normal : iterable of real
            Oriented nonzero Cartesian normal with three components.
        layers : iterable of iterables of length quantities
            At least one layer, with two or more Cartesian points per layer.
            All anchors in a layer must have the same projection onto the
            normal. Each must be strictly free inside the center hull and
            belong to the selected feature to evaluate its layer.
        lower_plane : length quantity, optional
            A Cartesian point defining a common parallel lower plane, below
            every layer in the direction of the normal. When supplied, also
            compare connectivity in the volume between both planes.
        separators : mapping of str to (length quantity, iterable of real), optional
            Named transverse planes, each defined by a Cartesian point and a
            nonzero normal. Use these planes to inspect gaps on their
            intersections with the layers.
        backend : {'auto', 'python', 'rust'}, default 'auto'
            Backend for strict point location, sections and separator chords.

        Returns
        -------
        FeatureLayerPassage
            Partitions of zero-based anchor indices in each section and
            optional capped volume. A layer is ``unavailable`` if any anchor
            lacks strictly free interior support on this feature. For a
            separated section, finite graph routes connect the first anchor
            to a representative of each other section group. These routes
            may leave the section or cap. On each separator, report every
            free gap and the anchors that can reach it in the same section.
            Plane offsets are projections in nm onto their returned
            primitive integer normals. Intermediate levels and the location
            of wall saddles require separate evidence.

        Raises
        ------
        ArgumentError
            An argument fails its public contract.
        ValueError
            Invalid planes or inconsistent captured feature support.
        ArithmeticError
            The supplied anchors disagree with the captured wet component.

        Examples
        --------
        >>> layers = [[left, right]]  # doctest: +SKIP
        >>> result = topo.get_feature_layer_passage('POC-1', (0, 0, 1), layers)  # doctest: +SKIP
        >>> result['layers'][0]['section']['anchor_groups']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_layer_passage import _feature_layer_passage

        return _feature_layer_passage(
            self,
            self.get_feature_by_id(feature_id),
            normal,
            layers,
            lower_plane,
            separators,
            backend,
        )

    @_layer_passage_arguments
    def get_feature_wall_events(
        self,
        feature_id: FeatureID,
        normal: Iterable[int | float | Fraction],
        layers: Iterable[Iterable[Any]],
        *,
        separators: Mapping[str, tuple[Any, Iterable[int | float | Fraction]]],
        backend: Literal['auto', 'python', 'rust'] = 'auto',
    ) -> FeatureWallEvents:
        """Locate exposed sphere and hull events on supplied separator planes.

        Parameters
        ----------
        feature_id : str
            Registered wet feature from a captured shared-face calculation.
        normal : iterable of real
            Oriented nonzero Cartesian normal with three components.
        layers : iterable of iterables of length quantities
            Two layers with matching lists of at least two Cartesian anchors,
            ordered along the normal. Corresponding anchors are joined by
            strictly free straight segments inside the selected feature.
        separators : mapping of str to (length quantity, iterable of real)
            Named transverse planes. Each plane uses a Cartesian point and a
            nonzero normal. Supply at least one plane that crosses the wall.
        backend : {'auto', 'python', 'rust'}, default 'auto'
            Backend for strict point location and the sampled sections.

        Returns
        -------
        FeatureWallEvents
            Event height bounds, Cartesian position bounds and source atoms
            for exposed contacts on each separator. A transverse contact of
            two spheres can identify a local gap opening or closure. The
            sampled section groups and gap incidence on either side show
            which anchors communicate at those heights. Each height is an
            offset in nm along the returned primitive integer normal.
            Exact window-edge contacts have their own records. A result
            describes the supplied separators and the tested sections.

        Raises
        ------
        ArgumentError
            An argument fails its public contract.
        ValueError
            The window, separators or captured wet support are invalid.

        Examples
        --------
        >>> result = topo.get_feature_wall_events(  # doctest: +SKIP
        ...     'POC-1', (0, 0, 1), [lower, upper], separators=planes
        ... )
        >>> result['separators']['wall']['events']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_wall_events import _feature_wall_events

        return _feature_wall_events(
            self,
            self.get_feature_by_id(feature_id),
            normal,
            layers,
            separators,
            backend,
        )

    @_layer_passage_arguments
    def infer_feature_wall_separators(
        self,
        feature_id: FeatureID,
        normal: Iterable[int | float | Fraction],
        layers: Iterable[Iterable[Any]],
        *,
        max_triplets: int = 4096,
        backend: Literal['auto', 'python', 'rust'] = 'auto',
    ) -> FeatureWallSeparatorInference:
        """Find wall planes separating two basin tracks of a strict wet feature.

        Parameters
        ----------
        feature_id : str
            Registered wet feature from a captured shared-face calculation.
        normal : iterable of real
            Oriented nonzero Cartesian normal with three components.
        layers : iterable of iterables of length quantities
            Lower and upper layers, with two basin anchors each.
            Corresponding anchors define strictly free straight tracks.
        max_triplets : int, default 4096
            Maximum number of wall atom triples to examine. The result is
            unresolved when the complete search would exceed this budget.
        backend : {'auto', 'python', 'rust'}, default 'auto'
            Backend for exact anchor location and sectional geometry.

        Returns
        -------
        FeatureWallSeparatorInference
            Every candidate whose wall atoms cover the base chord and whose
            free separator reaches both anchors in at least one section.
            One candidate gives a resolved result. Multiple candidates
            remain ambiguous. A supported join pairs an opening event with
            its gap connecting previously separate anchors. The pair uses
            the same two limiting atoms and positive wall area in the
            incident regions. Distinct tied pairs can share an event height.
            Supported joins on a resolved wall are available as parent
            motifs with spatial and height bounds. Ambiguous candidates
            retain their own join evidence for inspection.
            These evaluations belong to the supplied basin tracks and window.

        Raises
        ------
        ArgumentError
            An argument fails its public contract.
        ValueError
            Invalid layers or inconsistent captured wet support.

        Examples
        --------
        >>> inference = topo.infer_feature_wall_separators(  # doctest: +SKIP
        ...     'POC-1', (0, 0, 1), [lower, upper]
        ... )
        >>> inference['candidates']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_wall_separator_inference import _infer_wall_separators

        return _infer_wall_separators(
            self,
            self.get_feature_by_id(feature_id),
            normal,
            layers,
            max_triplets,
            backend,
        )

    @_shore_arguments
    def get_feature_atom_contacts(self, feature_id: FeatureID) -> FeatureAtomContacts:
        """Identify the atoms a spherical probe can touch from one wet feature.

        Parameters
        ----------
        feature_id : str
            Registered DFND wet parent or certified axial Chamber with
            ``connectivity_policy='shared_faces'``.

        Returns
        -------
        FeatureAtomContacts
            Source indices for carrier vertices, positive-area walls and all
            limiting contacts. Each selected atom has a highest contact
            dimension in ``atoms``. The kinds are ``excluded`` (None),
            ``isolated`` (0), ``curve`` (1) and ``patch`` (2).
            Each entry in ``regions[rid]['atoms']`` gives a representative
            limiting center and contact point as length quantities, with
            their defining rational point or chord in nm. The two areas
            follow :meth:`get_feature_wall_areas`. The calculation assumes
            a probe already in the feature, including an enclosed void.
            For a Chamber, read ``part_of`` for its parent and cut. Support
            requires free volume in that chamber. A shared region ID can
            contribute different contacts on the two sides.

        Raises
        ------
        ValueError
            Invalid parent or support, repeated centers or source indices,
            or nonpositive atom or probe radii.
        ArithmeticError
            The partition or contact dimensions disagree with the wall areas.

        Examples
        --------
        >>> row = topo.get_feature_atom_contacts('POC-1')  # doctest: +SKIP
        >>> row['support_atom_indices'], row['wall_atom_indices']  # doctest: +SKIP
        >>> row['contactable_atom_indices']  # doctest: +SKIP
        """
        feature = self.get_feature_by_id(feature_id)
        from topomt.dfnd.atom_contacts import _feature_atom_contacts

        return _feature_atom_contacts(self, feature)

    def get_feature_depth_profile(self, feature_id: FeatureID) -> FeatureDepthProfile:
        """Measure depth to the nearest exterior opening of a strict DFND feature.

        Parameters
        ----------
        feature_id : str
            Registered pocket, channel, void or percolating feature ID from
            a DFND calculation with ``connectivity_policy='shared_faces'``.

        Returns
        -------
        FeatureDepthProfile
            Detached records for this query. Depth counts interior crossings
            to the nearest opening. Incident regions have depth zero. Enclosed
            regions have undefined depth (``None``). All tied deepest regions
            are retained. Openings carry source atom indices and a public
            mouth ID when registered. Witnesses are rational coordinates in
            nm. Opening and region IDs are local to this result.

        Raises
        ------
        ValueError
            The ID, strict parent, opening support or required mouth is missing
            or inconsistent.

        Examples
        --------
        >>> profile = topo.get_feature_depth_profile('POC-1')  # doctest: +SKIP
        >>> profile['max_depth_hops']  # doctest: +SKIP
        """
        feature = self.get_feature_by_id(feature_id)
        from topomt.dfnd.feature_depth import _feature_depth

        return _feature_depth(self, feature)

    @_depth_arguments
    def get_feature_depth_motifs(
        self, feature_id: FeatureID, *, depth_cut_hops: int | None = None
    ) -> FeatureDepthMotifs:
        """Find depth cores and saddle passes of one strict DFND parent.

        Parameters
        ----------
        feature_id : str
            Registered wet parent from a captured shared-face calculation.
        depth_cut_hops : int, optional
            Minimum depth of the regions to include in the cut. A cut above
            every depth has no groups. Omit it to return just the motifs
            and their region inventory.

        Returns
        -------
        FeatureDepthMotifs
            Connected maxima of nearest-opening hop depth and the plateaus
            linking deeper groups at each merge. Crossing pairs are ordered
            from a pass to a deeper region and retain their patch and seam
            IDs. Each cut group reports all core IDs it contains. A core's
            ID is the smallest region ID of its birth plateau in this mesh.
            For an enclosed parent, depths and the cut are undefined.

        Raises
        ------
        ArgumentError
            The cut is not a nonnegative integer or the ID has the wrong type.
        ValueError
            The registered parent or its captured support is missing or inconsistent.

        Examples
        --------
        >>> motifs = topo.get_feature_depth_motifs('CHA-1', depth_cut_hops=2)  # doctest: +SKIP
        >>> motifs['cut']['groups']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_depth_motifs import _feature_depth_motifs

        return _feature_depth_motifs(
            self, self.get_feature_by_id(feature_id), depth_cut_hops
        )

    @_capacity_arguments
    def get_feature_axial_capacity(
        self,
        feature_id: FeatureID,
        *,
        backend: Literal['auto', 'python', 'rust'] = 'auto',
        include_chambers: bool = False,
        include_chamber_chain: bool = False,
    ) -> FeatureAxialCapacity:
        """Certify chamber peaks and throat limits on a matched-ring axis.

        Parameters
        ----------
        feature_id : str
            Registered wet feature from a captured shared-face calculation
            with two physical openings.
        backend : {'auto', 'python', 'rust'}, default 'auto'
            Strict backend for reprobes on the captured mesh.
        include_chambers : bool, default False
            For a verified single throat, measure two connected rooms and
            the intervening free patch at the original probe.
        include_chamber_chain : bool, default False
            Cut all verified throats together at the original probe.
            Measure one connected room per peak and one free portal
            between consecutive rooms. This leaves the registry unchanged.

        Returns
        -------
        FeatureAxialCapacity
            Spatial and radius enclosures on supports whose matching
            transverse atom rings certify the axial clearance maximum
            in each section. Each throat links adjacent capacity cores
            and includes passing and failing DFN observations. The route
            witnesses keep the limiting section and the original atom
            support. Each core includes its first join bounds, prominence
            and wet component at a probe chosen between them. An unavailable
            result gives the reason if the geometry cannot establish the
            axial certificate.
            The optional chamber motifs carry clipped region volumes, the
            original physical opening and registered mouth, when present.
            The shared interior patch carries its free area. Chamber
            qualification has its own status and reason.
            The optional `chamber_chain` orders rooms along `axis_nm`.
            Each room maps throat indices to its side of the portal
            and keeps its exterior openings separately. Part IDs are
            local to the partition. The chain has empty room and portal
            lists if the complete assignment cannot be established.

        Raises
        ------
        ArgumentError
            An argument fails its public contract.
        ValueError
            The captured feature support is inconsistent.

        Examples
        --------
        >>> geometry = topo.get_feature_axial_capacity('CHA-1')  # doctest: +SKIP
        >>> geometry['throats']  # doctest: +SKIP
        >>> result = topo.get_feature_axial_capacity('CHA-1', include_chamber_chain=True)  # doctest: +SKIP
        >>> result['chamber_chain']['rooms']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_axial_capacity import _feature_axial_capacity

        return _feature_axial_capacity(
            self,
            self.get_feature_by_id(feature_id),
            backend,
            include_chambers=include_chambers,
            include_chamber_chain=include_chamber_chain,
        )

    @_capacity_arguments
    def register_axial_chambers(
        self,
        feature_id: FeatureID,
        *,
        backend: Literal['auto', 'python', 'rust'] = 'auto',
    ) -> tuple[FeatureID, FeatureID]:
        """Register the two chambers certified within a matched-ring Channel.

        Parameters
        ----------
        feature_id : str
            A captured shared-face DFND Channel with two original Mouths.
        backend : {'auto', 'python', 'rust'}, default 'auto'
            Strict backend used to check the axial throat and its two pieces.

        Returns
        -------
        tuple of str
            Chamber IDs in axial order. Repeating the request reuses existing
            chambers on the same support. The directed containment and original
            opening evidence are available through ``get_part_of_relations``.

        Raises
        ------
        ValueError
            The channel, its openings or its two clipped extents do not support
            certified chamber registration. The registry is unchanged.

        Examples
        --------
        >>> left, right = topo.register_axial_chambers('CHA-1')  # doctest: +SKIP
        >>> (relation,) = topo.get_part_of_relations(left)  # doctest: +SKIP
        """
        parent = self.get_feature_by_id(feature_id)
        support = self.get_feature_spatial_support(feature_id)
        if parent.feature_type != 'channel' or not isinstance(support, SpatialSupport):
            raise ValueError(
                'Chamber registration requires a channel with captured support.'
            )
        report = self.get_feature_axial_capacity(
            feature_id, backend=backend, include_chambers=True
        )['chambers']
        section, portal = report['section'], report['portal']
        if report['status'] != 'resolved' or section is None or portal is None:
            raise ValueError(f'Cannot certify both chambers ({report["reason"]}).')
        left, right = report['motifs']
        if left['spatial_support'] == right['spatial_support']:
            raise ValueError('The two chambers require distinct captured support.')

        low, high = portal['area_interval']
        area = (
            float(puw.get_value(low, to_unit='nm**2')),
            float(puw.get_value(high, to_unit='nm**2')),
        )
        admitted = {
            r.child_support: r.child_id
            for r in self.get_part_of_relations(feature_id)
            if r.parent_id == feature_id
        }
        ids: list[FeatureID] = []
        pending: list[tuple[Chamber, PartOf]] = []
        for row in (left, right):
            child_support = row['spatial_support']
            if (
                not isinstance(child_support, SpatialSupport)
                or child_support.context != support.context
                or child_support == support
            ):
                raise ValueError('Chamber support must belong to the captured channel.')
            mouth_id = row['mouth_id']
            if mouth_id is None:
                raise ValueError('Each chamber requires its original registered Mouth.')
            mouth_support = self.get_feature_spatial_support(mouth_id)
            if (
                not isinstance(mouth_support, SpatialSupport)
                or mouth_support.kind != 'probe_center_opening'
                or mouth_support.context != support.context
            ):
                raise ValueError(
                    'The chamber Mouth must belong to the captured support.'
                )
            if child_support in admitted:
                ids.append(admitted[child_support])
                continue

            child_id = self._make_next_feature_id('chamber', reserved=tuple(ids))
            chamber = Chamber(feature_id=child_id, source_id=child_support.key)
            low, high = row['volume_interval']
            volume = (
                float(puw.get_value(low, to_unit='nm**3')),
                float(puw.get_value(high, to_unit='nm**3')),
            )
            relation = PartOf(
                child_id=child_id,
                parent_id=feature_id,
                child_support=child_support,
                parent_support=support,
                mouth_id=mouth_id,
                mouth_support=mouth_support,
                opening_id=row['opening_id'],
                portal_id=portal['portal_id'],
                side=row['side'],
                position_nm=tuple(section['position_nm']),
                normal=tuple(section['normal']),
                core_witness_nm=tuple(row['core_witness_nm']),
                volume_interval_nm3=volume,
                portal_area_interval_nm2=area,
            )
            pending.append((chamber, relation))
            ids.append(child_id)

        self._admit_chambers(pending)
        a, b = ids
        return a, b

    def _admit_chambers(self, pending: list[tuple[Chamber, PartOf]]) -> None:
        """Insert only new chambers, rolling back this batch on interruption."""
        for chamber, _ in pending:
            self._validate_new_feature(chamber)
        try:
            for chamber, relation in pending:
                self._add_feature(chamber, relation.child_support)
                self._part_of[relation.child_id] = relation
        except BaseException:
            for chamber, relation in reversed(pending):
                if self._features.get(relation.child_id) is chamber:
                    self.remove_feature(relation.child_id)
            raise

    @_capacity_arguments
    def register_axial_chamber_chain(
        self,
        feature_id: FeatureID,
        *,
        backend: Literal['auto', 'python', 'rust'] = 'auto',
    ) -> tuple[FeatureID, ...]:
        """Register every connected room of a certified axial channel.

        Parameters
        ----------
        feature_id : str
            Captured shared-face DFND Channel with matched transverse rings.
        backend : {'auto', 'python', 'rust'}, default 'auto'
            Strict backend for axial reprobes and ownership checks.

        Returns
        -------
        tuple of str
            Chamber IDs in opening-chord order. Each chamber has one
            containment record. Interior chambers have two portals and
            no exterior mouth. Repeated calls preserve existing IDs.

        Raises
        ------
        KeyError
            The feature ID is absent.
        ValueError
            The complete chain or its captured support cannot be verified.
            No partial chain is added.

        Examples
        --------
        >>> ids = topo.register_axial_chamber_chain('CHA-1')  # doctest: +SKIP
        >>> (room,) = topo.get_part_of_relations(ids[1])  # doctest: +SKIP
        >>> [p.side for p in room.portals]  # doctest: +SKIP
        """
        from topomt.dfnd._axial_registration import _chain_relations

        links = _chain_relations(self, feature_id, backend)
        pending = [
            (Chamber(feature_id=r.child_id, source_id=r.child_support.key), r)
            for r in links
            if r.child_id not in self._part_of
        ]
        self._admit_chambers(pending)
        return tuple(r.child_id for r in links)

    @_capacity_arguments
    def get_feature_capacity_motifs(
        self,
        feature_id: FeatureID,
        probe_radii: Any,
        *,
        backend: Literal['auto', 'python', 'rust'] = 'auto',
    ) -> FeatureCapacityMotifs:
        """Follow capacity cores and joins back to a registered wet parent.

        Parameters
        ----------
        feature_id : str
            Registered wet feature from a captured shared-face calculation.
        probe_radii : length quantity
            Vector of distinct radii at or above the captured probe, with at
            least one larger value. The original probe is included automatically.
        backend : {'auto', 'python', 'rust'}, default 'auto'
            Strict clipping backend for additional radius cuts and point location.

        Returns
        -------
        FeatureCapacityMotifs
            The original openings and each sampled subset of the parent, in
            decreasing radius order. The bounds on branch appearance and
            first interior join are in nm. The passing endpoint is the smaller
            radius. A missing larger endpoint means a one-sided capacity bound.
            Join witnesses give finite routes at the passing cut. Core IDs
            belong to this sweep and cut-local IDs refer to the supplied result
            keys. With incomplete component lineage the core inventory is
            unresolved, with the observed cuts retained.

        Raises
        ------
        ArgumentError
            An input fails its public contract.
        ValueError
            Missing or inconsistent strict support, or an unsuitable radius range.
        ArithmeticError
            The reported join lacks a finite route in the receiving graph.

        Examples
        --------
        >>> motifs = topo.get_feature_capacity_motifs('CHA-1', puw.quantity([2.2, 3.1], 'angstroms'))  # doctest: +SKIP
        >>> motifs['cores']  # doctest: +SKIP
        """
        from topomt.dfnd.feature_capacity_motifs import _feature_capacity_motifs

        return _feature_capacity_motifs(
            self, self.get_feature_by_id(feature_id), probe_radii, backend
        )

    def get_channel_mouth_profile(self, feature_id: FeatureID) -> ChannelMouthProfile:
        """Measure distances and first-exit probabilities to every mouth of a channel.

        Parameters
        ----------
        feature_id : str
            Registered channel or branched-channel ID from a DFND
            ``shared_faces`` calculation at a fixed probe radius.

        Returns
        -------
        dict
            Query identity, probe radius in nm, public mouth IDs mapped to
            native opening IDs, and local region records. For each mouth,
            ``distance_hops`` counts interior crossings to an incident region
            and ``first_exit_probability`` gives the chance of first leaving
            through it. Every free crossing has equal weight. Region IDs
            are local to the returned result key.

        Raises
        ------
        ValueError
            The feature, strict graph or complete set of registered mouths is unavailable.
        ArithmeticError
            The first-exit solution fails its numerical checks.

        Examples
        --------
        >>> profile = topo.get_channel_mouth_profile('CHA-1')  # doctest: +SKIP
        >>> region = next(iter(profile['regions'].values()))  # doctest: +SKIP
        >>> region['mouths']  # doctest: +SKIP
        """
        channel = self.get_feature_by_id(feature_id)
        data = getattr(self, 'dfnd', None)
        if (
            channel.feature_type not in ('channel', 'branched_channel')
            or channel.source != 'dfnd'
            or data is None
        ):
            raise ValueError(
                'A channel mouth profile requires a registered strict DFND channel'
            )
        from topomt.dfnd.mouth_profile import _channel_profile

        return _channel_profile(data, channel, self.children_of(feature_id))

    def children_of(
        self, feature_id: FeatureID, as_feature_ids=False
    ) -> set[BaseFeature] | set[FeatureID]:
        if as_feature_ids:
            return self._children_of[feature_id]
        else:
            return set([self._features[fid] for fid in self._children_of[feature_id]])

    def parents_of(
        self, feature_id: FeatureID, as_feature_ids=False
    ) -> set[BaseFeature] | set[FeatureID]:
        if as_feature_ids:
            return self._parents_of[feature_id]
        else:
            return set([self._features[fid] for fid in self._parents_of[feature_id]])

    def info(self) -> TopographyInfo:
        """Return counts by type, shape and integer dimension, plus the total.

        Returns
        -------
        TopographyInfo
            Detached count dictionaries and an integer ``total``. Empty
            dimensionality indexes remain visible with zero counts.

        Examples
        --------
        >>> from topomt import Topography
        >>> Topography().info()['by_dimensionality']
        {0: 0, 1: 0, 2: 0}
        """
        return {
            'by_type': {ftype: len(ids) for ftype, ids in self._by_type.items()},
            'by_shape': {shape: len(ids) for shape, ids in self._by_shape.items()},
            'by_dimensionality': {
                dim: len(ids) for dim, ids in self._by_dimensionality.items()
            },
            'total': len(self._features),
        }

    def to_records(self) -> list[dict[str, object]]:
        records = []
        for fid, feat in self._features.items():
            records.append(
                {
                    'id': fid,
                    'type': feat.feature_type,
                    'shape': feat.shape_type,
                    'dim': feat.dimensionality,
                }
            )
        return records

    def show(self, **kwargs):
        """
        Visualize the topography using molsysmt.view.
        """
        from molsysmt import view as msm_view

        context = self.input_context
        molecular_system = (
            context.recover_molecular_system()
            if context is not None
            else self._molecular_system
        )
        view = msm_view(molecular_system, standard=True, **kwargs)

        for fid, feature in self._features.items():
            if feature.feature_type == 'pocket':
                if feature.atom_indices is not None:
                    indices = feature.atom_indices
                    if context is not None:
                        indices = context.local_atom_indices(
                            indices, source_id=context.source_id
                        )
                    sel = '@' + ','.join(map(str, indices))
                    # Assign a color per pocket or a default one
                    view.add_surface(sel, opacity='0.3', color='red')

        return view

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    # auxiliary functions
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

    def _make_next_feature_id(
        self, feature_type: FeatureType, *, reserved: tuple[FeatureID, ...] = ()
    ) -> FeatureID:
        """
        Generate the next default feature id for a given feature type.
        E.g., for feature_type 'pocket', returns 'POC-1', 'VOI-20', etc.
        """

        prefix = _FEATURE_PREFIXES.get(feature_type, feature_type[:3].upper())
        index = 1
        while f'{prefix}-{index}' in self._features or f'{prefix}-{index}' in reserved:
            index += 1
        return f'{prefix}-{index}'


def _validate_child_parent_compat(child: BaseFeature, parent: BaseFeature) -> None:

    if parent.dimensionality != 2:
        raise ValueError('Parent must be 2D (Feature2D)')

    if child.dimensionality not in (0, 1):
        raise ValueError('Child must be 0D or 1D')

    if child.feature_type == 'mouth' and parent.shape_type != 'concavity':
        raise ValueError('Mouth must attach to a concavity feature')

    if child.feature_type == 'base_rim' and parent.shape_type != 'convexity':
        raise ValueError('BaseRim must attach to a convexity')
