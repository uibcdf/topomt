"""Public records of one evaluation against a frozen DFND support."""

from collections.abc import Iterable, Mapping
from typing import TYPE_CHECKING, Any, Literal, NotRequired, TypedDict

from topomt._ackredit import attribution_of
from topomt._private.arg_digestion.feature_pose import _pose_arguments

from ._face_contacts import _SweepVolume
from .input_context import InputContext
from .relations import PartOf

if TYPE_CHECKING:
    from topomt.dfnd.feature_pose import _PoseReference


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
    method: Literal['resident_carrier_power_flux_v1', 'axial_chamber_power_flux_v1']
    tetrahedron_ids: tuple[int, ...]
    clipped_tetrahedron_ids: tuple[int, ...]
    shared_tetrahedron_ids: tuple[int, ...]
    reference_volume: _Measure
    occupied_volume: _Measure
    occupied_fraction: _Measure


class _Unavailable(TypedDict):
    status: Literal['not_computed', 'unsupported']
    reason: str
    shared_tetrahedron_ids: NotRequired[tuple[int, ...]]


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
    allow_shared_carriers: bool
    occupancy: _Occupancy | _Unavailable
    source_attribution: dict[str, Any] | None
    reference_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class PoseReachEvaluation(TypedDict):
    """Probe-body coverage of an aligned pose at one captured radius."""

    status: Literal['bounded', 'unresolved']
    pose_volume: _SweepVolume
    outside: _SweepVolume
    clash: _SweepVolume
    reached: _SweepVolume
    unreached: _SweepVolume
    occupied: _SweepVolume
    shared: _SweepVolume
    by_feature: dict[str, _SweepVolume]
    by_owner_set: dict[tuple[str, ...], _SweepVolume]
    owner_sets_complete: bool
    unresolved_upper: Any
    method: Literal['dfnd_pose_reach_v1']
    component_keys: dict[str, str]
    mesh_key: str
    result_key: str
    source_id: str
    reference_input: InputContext
    probe_radius: Any
    connectivity_policy: Literal['shared_faces']
    pose: _Pose
    window: Any | None
    source_depth: int
    joint_partial_limit: Literal[3]
    max_unresolved_fraction: float
    source_attribution: dict[str, Any] | None
    scientific_attribution: dict[str, Any]


class FeaturePoseEvaluator:
    """Evaluate multiple poses on one captured feature.

    Parameters
    ----------
    reference : internal DFND reference
        Obtain the evaluator from `Topography.get_feature_pose_evaluator`.
        It keeps the original feature, frame, probe, wall and optional
        reference volumes even after the registry changes.

    Examples
    --------
    >>> reader = topo.get_feature_pose_evaluator('CHM-1')  # doctest: +SKIP
    >>> reader.feature_id  # doctest: +SKIP
    'CHM-1'
    """

    def __init__(self, reference: '_PoseReference') -> None:
        self._reference = reference

    @property
    def feature_id(self) -> str:
        """Return the historical feature ID."""
        return self._reference.feature_id

    @property
    def source_id(self) -> str:
        """Return the source occurrence of the reference geometry."""
        return self._reference.context.source_id

    @_pose_arguments
    def evaluate(
        self,
        pose_coordinates: Any,
        pose_radii: Any,
        *,
        pose_id: str,
        cutoff: Any,
        pose_atom_indices: Iterable[int] | None = None,
        pose_structure_index: int | None = None,
        participants: Mapping[str, Iterable[int]] | None = None,
        reference_atom_map: Mapping[int, int] | None = None,
        alignment: Literal['identity'] = 'identity',
        pbc: Literal[False] = False,
    ) -> FeaturePoseEvaluation:
        """Measure one pose without retaining participant data for the next.

        Parameters
        ----------
        pose_coordinates, pose_radii : quantities
            Prealigned (N, 3) centers and N positive unexpanded radii.
        pose_id : str
            Name for this pose. The result also identifies its exact inputs.
        cutoff : quantity
            Inclusive center distance for wall contacts.
        pose_atom_indices : iterable of int, optional
            Distinct original IDs in row order. Defaults to 0 through N-1.
        pose_structure_index : int, optional
            Original frame of the participant.
        participants : mapping, optional
            Named groups covering the pose atoms. Groups can overlap.
        reference_atom_map : mapping, optional
            Pose to reference index map for excluding verified self-pairs.
        alignment, pbc
            Only identity alignment and nonperiodic coordinates are supported.

        Returns
        -------
        FeaturePoseEvaluation
            Fresh contacts and the occupancy requested at preparation.
            The reference attribution identifies the reused calculation.

        Raises
        ------
        ValueError
            The participant axes, membership or correspondence disagree.
        ArithmeticError
            The volume cannot be reconciled with the reference.

        Examples
        --------
        >>> result = reader.evaluate(  # doctest: +SKIP
        ...     centers, radii, pose_id='pose-1', cutoff=cutoff)
        """
        from topomt.dfnd.feature_pose import _apply_pose, _pose_input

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
        return _apply_pose(
            self._reference, pose, cutoff, reference_attribution=attribution_of(self)
        )
