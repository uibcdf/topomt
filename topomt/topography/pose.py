"""Public records of one evaluation against a frozen DFND support."""

from typing import Any, Literal, TypedDict

from .input_context import InputContext
from .relations import PartOf


class _Pose(TypedDict):
    pose_id: str
    key: str
    coordinates: Any
    radii: Any
    radii_model: Literal['provided']
    structure_index: int | None
    alignment: Literal['identity']
    pbc: Literal[False]
    atom_indices: tuple[int, ...]
    participants: dict[str, tuple[int, ...]]
    reference_atom_map: dict[int, int]


class _Contacts(TypedDict):
    method: Literal['distance_at_most_cutoff']
    atom_role: Literal['positive_area_wall']
    cutoff: Any
    wall_atom_indices: tuple[int, ...]
    pairs: tuple[tuple[int, int], ...]
    by_participant: dict[str, tuple[tuple[int, int], ...]]


class _Measure(TypedDict):
    status: Literal['zero', 'bounded', 'unresolved', 'undefined']
    interval: tuple[Any, Any] | None
    value: Any | None


class _Occupancy(TypedDict):
    status: Literal['computed']
    method: Literal['resident_carrier_power_flux_v1']
    tetrahedron_ids: tuple[int, ...]
    shared_tetrahedron_ids: tuple[int, ...]
    reference_volume: _Measure
    occupied_volume: _Measure
    occupied_fraction: _Measure


class _Unavailable(TypedDict):
    status: Literal['not_computed', 'unsupported']
    reason: str


class FeaturePoseEvaluation(TypedDict):
    """Independent single-pose contacts and occupancy with historical inputs."""

    method: Literal['dfnd_feature_pose_v1']
    feature_id: str
    feature_type: str
    part_of: PartOf | None
    mesh_key: str
    result_key: str
    component_key: str
    source_id: str
    reference_input: InputContext
    probe_radius: Any
    pose: _Pose
    contacts: _Contacts
    occupancy: _Occupancy | _Unavailable
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]
