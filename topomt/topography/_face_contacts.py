"""Typed records for reading strict DFND contacts at either scope."""

from typing import Any, Literal, NotRequired, TypedDict

from topomt.features.BaseFeature import FeatureID, FeatureType

from .relations import PartOf


class _ContactCell(TypedDict):
    atom_indices: list[int]
    region_ids: list[int]
    state: Literal['wet', 'dry']
    face_class: Literal['sealed', 'coast', 'open']
    permeable_face_ids: list[int]


class _Side(TypedDict):
    tetrahedron_id: int
    face_id: int
    local_face_index: int
    atom_indices: list[int]


class _Passage(TypedDict):
    component_id: int
    region_ids: list[int]
    patch_ids: list[int]
    seam_id: int | None
    opening_id: int | None
    mouth_id: FeatureID | None
    witness_nm: list[str]


class _Piece(TypedDict):
    kind: Literal['wet_wet', 'shore', 'dry_dry', 'wet_hull', 'dry_hull']
    sides: list[_Side]
    polygon_nm: list[list[str]]
    blocked_support: Literal['whole', 'complement']
    n_passages: int
    passages: list[_Passage]


class _ContactSource(TypedDict):
    mesh_key: str
    result_key: str
    structure_index: int | None
    length_unit: Literal['nm']
    probe_radius_nm: float
    dry_adjacency: str
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class FaceContacts(_ContactSource):
    """Structural polygons and their free crossings at one probe radius."""

    cells: dict[int, _ContactCell]
    pieces: dict[int, _Piece]


class _ContactOwner(TypedDict):
    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    region_ids: list[int]


class FeatureFaceContacts(FaceContacts, _ContactOwner):
    """Carrier neighborhood and passages owned by a registered strict parent."""


_ReachStatus = Literal['reached', 'threshold', 'excluded', 'gap', 'unresolved']


class _LocalReach(TypedDict):
    status: _ReachStatus
    center_nm: NotRequired[list[str]]
    beach_nm: NotRequired[list[str]]
    past_beach_nm: NotRequired[list[str]]
    distance_lower_nm: NotRequired[str]
    limit_nm: NotRequired[list[str]]
    approach_nm: NotRequired[list[str]]


class _Shore(TypedDict):
    wet_tetrahedron_id: int
    dry_tetrahedron_id: int
    wet_atom_indices: list[int]
    dry_atom_indices: list[int]
    polygon_nm: list[list[str]]
    regions: dict[int, _LocalReach]


class FeatureLocalBeaches(_ContactSource, _ContactOwner):
    """Strict reach by polygon and incident local region on a captured mesh."""

    method: Literal['local_power_cell_bounds']
    max_cuts: int
    shores: dict[int, _Shore]


class _SourceCell(TypedDict):
    tetrahedron_id: int
    atom_indices: list[int]


class _RemoteReach(_LocalReach):
    region_id: NotRequired[int]


class _Placement(TypedDict):
    region_id: int
    center_nm: list[str]


class _Overlap(TypedDict):
    status: Literal['witnessed', 'excluded', 'unresolved']
    local: NotRequired[_Placement]
    remote: NotRequired[_Placement]
    beach_nm: NotRequired[list[str]]
    past_beach_nm: NotRequired[list[str]]


class _ShoreReach(_Shore):
    local_status: _ReachStatus
    remote: _RemoteReach | None
    status: _ReachStatus
    overlap: _Overlap | None


class FeatureShoreReach(_ContactSource, _ContactOwner):
    """Local, remote and joint probe placements for a finite DFND parent."""

    method: Literal['component_power_cell_bounds']
    max_cuts: int
    sources: dict[int, _SourceCell]
    shores: dict[int, _ShoreReach]


class _FreeArea(TypedDict):
    status: Literal['bounded', 'exact', 'unresolved']
    area: Any | None
    interval: tuple[Any, Any]


class _ShoreMeasures(TypedDict):
    leaves: int
    total: _FreeArea
    local: _FreeArea
    remote: _FreeArea
    union: _FreeArea
    overlap: _FreeArea
    local_only: _FreeArea
    remote_only: _FreeArea


class _ShorePiece(_ShoreMeasures):
    depth: int
    piece_id: int
    wet_tetrahedron_id: int
    dry_tetrahedron_id: int
    polygon_nm: list[list[str]]
    local_region_ids: list[int]


class _ShoreQuery(_ContactSource, _ContactOwner):
    sources: dict[int, _SourceCell]
    source_depth: int
    max_width: Any | None


class FeatureShoreAreas(_ShoreQuery, _ShorePiece):
    """Areas and absolute bounds for one incident polygon of a wet parent."""

    method: Literal['adaptive_shore_coverage']


class FeatureShoreCoverage(_ShoreQuery, _ShoreMeasures):
    """Coverage of all incident shores, with one record per polygon."""

    method: Literal['component_shore_coverage']
    depth: int
    refine_depth: int | None
    refined: list[int]
    shores: dict[int, _ShorePiece]
    undecided: list[int]


class _SweepVolume(TypedDict):
    status: Literal['bounded', 'exact', 'unresolved']
    volume: Any | None
    interval: tuple[Any, Any]


class _DryShore(TypedDict):
    wet_tetrahedron_id: int
    polygon_nm: list[list[str]]
    local_region_ids: list[int]
    local: _SweepVolume
    remote: _SweepVolume
    overlap: _SweepVolume


class FeatureDrySweep(_ContactSource, _ContactOwner):
    """Swept volume in one dry tetrahedron with optional incident shores."""

    method: Literal['adaptive_dry_sweep']
    tetrahedron_id: int
    atom_indices: list[int]
    sources: dict[int, _SourceCell]
    depth: int
    source_depth: int
    max_width: Any | None
    leaves: int
    total: _SweepVolume
    union: _SweepVolume
    shores: dict[int, _DryShore]


class _PastBeachCell(TypedDict):
    atom_indices: list[int]
    shore_ids: list[int]
    depth: int
    reach: Literal['reached', 'excluded', 'unresolved']
    total: _SweepVolume
    union: _SweepVolume


class FeaturePastBeachVolume(_ContactSource, _ContactOwner):
    """Component sweep over the whole dry mesh and its individual cells."""

    method: Literal['adaptive_past_beach_volume']
    sources: dict[int, _SourceCell]
    depth: int
    source_depth: int
    max_steps: int
    max_width: Any | None
    target_width: Any
    width_steps: int
    refinements: list[tuple[int, int]]
    undecided: list[int]
    total: _SweepVolume
    union: _SweepVolume
    with_shore: _SweepVolume
    without_shore: _SweepVolume
    cells: dict[int, _PastBeachCell]


class _SweepOwner(_ContactOwner):
    sources: dict[int, _SourceCell]


class _OwnerVolumes(TypedDict):
    center: _SweepVolume
    swept: _SweepVolume
    exclusive: _SweepVolume
    overlap: _SweepVolume


class _SweepSummary(TypedDict):
    total: _SweepVolume
    center: _SweepVolume
    union: _SweepVolume
    overlap: _SweepVolume
    by_feature: dict[FeatureID, _OwnerVolumes]


class _SweepCell(_SweepSummary):
    atom_indices: list[int]
    region_ids: list[int]
    state: Literal['wet', 'dry']
    leaves: int


class SweptVolume(_ContactSource, _SweepSummary):
    """Probe-body coverage by selected wet parents inside the captured hull."""

    method: Literal['probe_body_sweep']
    owners: dict[FeatureID, _SweepOwner]
    depth: int
    source_depth: int
    max_width: Any | None
    cells: dict[int, _SweepCell]
    wet: _SweepSummary
    dry: _SweepSummary


class _PatchArea(_Side, _FreeArea):
    region_id: int
    opening_id: int
    witness_nm: list[str]


class _OpeningArea(_FreeArea):
    external_link_key: str
    mouth_id: FeatureID | None
    atom_indices: list[int]
    patch_ids: list[int]
    region_ids: list[int]


class FeatureOpeningAreas(_FreeArea):
    """Free planar hull area for a registered parent and its physical openings."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius: Any
    method: Literal['planar_power_edge_flux']
    openings: dict[int, _OpeningArea]
    patches: dict[int, _PatchArea]
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _SurfacePair(TypedDict):
    wall: _FreeArea
    contact: _FreeArea


class _WallPiece(_SurfacePair):
    atom_index: int
    free_witness_nm: list[str]


class _WallPatch(_SurfacePair):
    atom_indices: tuple[int, ...]
    piece_ids: tuple[int, ...]


class FeatureWallPatches(_SurfacePair):
    """Connected portions of a measured center wall for selected source atoms."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    source_id: str
    probe_radius: Any
    method: Literal['positive_arc_wall_patches']
    part_of: PartOf | None
    selected_atom_indices: tuple[int, ...]
    pieces: dict[int, _WallPiece]
    joins: tuple[tuple[int, int], ...]
    patches: list[_WallPatch]
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _AtomAreas(_SurfacePair):
    region_ids: list[int]


class _RegionAreas(_SurfacePair):
    tetrahedron_id: int
    atom_indices: list[int]
    witness_nm: list[str]
    atoms: dict[int, _SurfacePair]


class FeatureWallAreas(_SurfacePair):
    """Expanded and atomic surfaces indexed by contributing atom and region."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius: Any
    method: Literal['spherical_power_edge_flux']
    part_of: NotRequired[PartOf]
    atoms: dict[int, _AtomAreas]
    regions: dict[int, _RegionAreas]
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class _SlabWallAtomAreas(_SurfacePair):
    incident_dry_bank_ids: list[str]


class _SlabWallAreas(_SurfacePair):
    atoms: dict[int, _SlabWallAtomAreas]


class _SlabShore(TypedDict):
    dry_component_id: str
    dry_tetrahedron_id: int
    wet_tetrahedron_id: int
    wet_carrier_witness_nm: list[str]
    polygon_nm: list[list[str]]
    area_squared_nm4: str
    area: _FreeArea


class _SlabDryBank(TypedDict):
    component_key: str
    shore_ids: list[int]
    dry_tetrahedron_ids: list[int]
    shore_area: _FreeArea


class SlabBoundary(TypedDict):
    """Curved wall and structural shores of the selected connected slab piece."""

    selected_piece_id: int
    dry_adjacency: str
    wall: _SlabWallAreas
    shores: dict[int, _SlabShore]
    dry_banks: dict[str, _SlabDryBank]


class _AtomRole(_SurfacePair):
    kind: Literal['excluded', 'isolated', 'curve', 'patch']
    dimension: int | None
    support_region_ids: list[int]
    region_ids: list[int]


class _LimitingContact(_SurfacePair):
    kind: Literal['isolated', 'curve', 'patch']
    dimension: int
    approach_atom_index: int
    approach_nm: list[str]
    limit_nm: list[str] | None
    chord_nm: tuple[list[str], list[str]] | None
    limiting_center: Any
    contact_point: Any


class _RegionContacts(_SurfacePair):
    tetrahedron_id: int
    atom_indices: list[int]
    witness_nm: list[str]
    atoms: dict[int, _LimitingContact]


class FeatureAtomContacts(_SurfacePair):
    """Overlapping atom roles and one limiting placement per region and atom."""

    feature_id: FeatureID
    feature_type: FeatureType
    component_id: int
    component_key: str
    result_key: str
    mesh_key: str
    structure_index: int | None
    probe_radius: Any
    method: Literal['power_cell_limiting_contacts']
    part_of: NotRequired[PartOf]
    support_atom_indices: list[int]
    wall_atom_indices: list[int]
    contactable_atom_indices: list[int]
    atoms: dict[int, _AtomRole]
    regions: dict[int, _RegionContacts]
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]
