import warnings
from dataclasses import dataclass
from typing import Any, Literal

import molsysmt as msm
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed, scientific_call
from topomt.delaunay_mesh import DelaunayMesh
from topomt.tools.geometry.arrays import _GeometrySnapshot, immutable_array
from topomt.tools.tessellation import mouth_area_from_faces
from topomt.topography.input_context import InputContext

from . import families as fam
from . import region_graph as shared
from .classify import classify_topology, topology_family
from .config import DFNDMeshConfig, DFNDQuery
from .core._native_clipping import _worker_count
from .core.clearance import (
    _KIND_BY_CODE,
    _face_intrusion_flags,
    face_gate_radius_batch,
    tetrahedron_residence_radius_batch,
)
from .core.dry_contacts import _DryContacts, _hop_depths
from .core.physical_boundary import compute_boundary_connectivity
from .core.solvent_volume import tetrahedron_solvent_volume_estimate_batch
from .identity import (
    canonical_tetrahedron_support,
    component_key,
    component_sort_key,
    external_link_key,
    external_link_support_key,
    motif_key,
    patch_support_key,
    result_key,
    substrate_key,
    support_key,
)


def _angstrom_or_quantity_to_nm(value):
    """Convert a length to nanometers (DFND's internal unit).

    A PyUnitWizard quantity is converted from its own unit. A bare number/array
    is interpreted as angstroms — the cavity-detection domain convention for
    the ``from_coordinates_and_radii`` toy-system entry point and the legacy
    scalar arguments — and scaled to nm. ``None`` passes through.
    """
    if value is None:
        return None
    if puw.is_quantity(value):
        return puw.get_value(value, to_unit='nm')
    arr = np.asarray(value, dtype=float) * 0.1
    return float(arr) if arr.ndim == 0 else arr


def _component_center(
    atom_coords: np.ndarray,
    tetra_atoms: np.ndarray,
    simplex_volumes: np.ndarray,
    nodes: list[int],
) -> np.ndarray:
    """Volume-weighted geometric centroid of the union of tetrahedra in ``nodes``.

    Why not ``mean(simplex_centers[nodes])``: ``simplex_centers`` are weighted
    circumcenters; for sliver tetrahedra on the convex-hull periphery they can
    sit thousands of angstroms away from the molecule, blowing up the average
    centroid (the bug that hid the structure in the viewer for any pocket
    touching the OCEAN).
    """
    barycenters = atom_coords[tetra_atoms[nodes]].mean(axis=1)
    volumes = np.asarray(simplex_volumes[nodes], dtype=float)
    total = float(volumes.sum())
    if total > 0.0:
        return np.average(barycenters, axis=0, weights=volumes)
    return barycenters.mean(axis=0)


@dataclass(frozen=True)
class _QueryStates:
    residence_slack: float
    permeability_slack: float
    residence_delta: np.ndarray
    resident: np.ndarray
    marginal_residence: np.ndarray
    face_delta: np.ndarray
    face_permeable: np.ndarray
    face_marginal: np.ndarray
    intrusion_suspect: np.ndarray
    n_permeable_contacts: np.ndarray
    connector_candidate: np.ndarray
    transit_connector: np.ndarray
    terminal_contact: np.ndarray
    finite_transit: np.ndarray


@dataclass(frozen=True)
class _TransitEdges:
    valid_edge_mask: np.ndarray
    valid_sources: np.ndarray
    valid_targets: np.ndarray
    transit_edge_per_tet_face: np.ndarray


class DelaunayFlowNetwork(_GeometrySnapshot):
    """DFND substrate owning a protected snapshot of its input geometry.

    Coordinates and atomic radii are retained in nm, with the resolved
    local-to-source atom map. Public arrays are read-only views, shared across
    probe queries. Changing input requires a new network; a live molecular-system
    reference is retained for provenance and does not retarget cached geometry.
    """

    def __init__(
        self,
        molecular_system,
        selection='all',
        structure_indices=0,
        epsilon=1e-7,
        hydrogen_policy='exclude',
        radii_model='vdw',
        *,
        triangulation_provider: Literal['scipy', 'trux'] = 'scipy',
        trux_tie_policy: Literal['strict', 'symbolic'] = 'strict',
        wall_chemistry: Literal['hydrophobic_sites'] | None = None,
    ):
        if wall_chemistry is not None:
            from topomt._private.arg_digestion.argument.wall_chemistry import (
                digest_wall_chemistry,
            )

            digest_wall_chemistry(wall_chemistry)
        self.molecular_system = molecular_system
        self.mesh_config = DFNDMeshConfig(
            selection=selection,
            structure_indices=structure_indices,
            epsilon=epsilon,
            hydrogen_policy=hydrogen_policy,
            radii_model=radii_model,
            triangulation_provider=triangulation_provider,
            trux_tie_policy=trux_tie_policy,
        )
        self.selection = self.mesh_config.selection
        frames = np.asarray(self.mesh_config.structure_indices)
        if (
            frames.size != 1
            or frames.ndim > 1
            or frames.dtype.kind not in 'iu'
            or int(frames.flat[0]) < 0
        ):
            raise ValueError(
                'DFND requires a single explicit non-negative frame index.'
            )
        frame_index = int(frames.flat[0])
        self.structure_indices = self.mesh_config.structure_indices
        self.epsilon = self.mesh_config.epsilon
        self.hydrogen_policy = self.mesh_config.hydrogen_policy
        self.radii_model = self.mesh_config.radii_model

        topo = msm.convert(
            molecular_system,
            to_form='molsysmt.MolSys',
            structure_indices=frame_index,
        )
        atom_indices, atom_coords, atom_radii = self._selected_geometry(
            topo, self.selection, self.hydrogen_policy, self.radii_model
        )

        self._initialize_geometry(atom_coords, atom_radii, atom_indices)
        self._input_context = InputContext(
            coordinates=puw.quantity(self.atom_coords, 'nm'),
            radii=puw.quantity(self.atom_radii, 'nm'),
            atom_indices=self.atom_indices_map,
            selection=self.selection,
            structure_index=frame_index,
            selection_syntax='MolSysMT',
            hydrogen_policy=self.hydrogen_policy,
            radii_model=self.radii_model,
            molecular_system=msm.extract(topo, selection=atom_indices),
        )
        if wall_chemistry is not None:
            from topomt.topography.wall_chemistry import _capture_sites

            self._wall_sites = _capture_sites(topo, self.input_context)

    @property
    def input_context(self) -> InputContext:
        """Return the captured geometry, source mapping and recoverable frame.

        Returns
        -------
        InputContext
            Read-only selected input, shared across probe queries.
        """
        return self._input_context

    @staticmethod
    def _selected_geometry(topo, selection, hydrogen_policy, radii_model):
        """Use identical atom, frame and radius rules for capture and later checks."""
        indices = DelaunayFlowNetwork._select_atoms(topo, selection, hydrogen_policy)
        coords = msm.get(topo, selection=indices, coordinates=True)
        radii = msm.physchem.get_atomic_radius(
            topo,
            element='atom',
            selection=indices,
            definition=radii_model,
            syntax='MolSysMT',
        )
        return (
            indices,
            puw.get_value(coords, to_unit='nm')[0],
            puw.get_value(radii, to_unit='nm'),
        )

    @staticmethod
    def _select_atoms(topo, selection, hydrogen_policy):
        atom_indices = np.asarray(msm.select(topo, selection=selection), dtype=int)
        if atom_indices.size == 0:
            raise ValueError('DFND selection produced no atoms.')
        if hydrogen_policy == 'exclude':
            atom_indices = np.asarray(
                msm.select(topo, selection='atom_type != "H"', mask=atom_indices),
                dtype=int,
            )
            if atom_indices.size == 0:
                raise ValueError(
                    'DFND selection produced no non-hydrogen atoms after hydrogen exclusion.'
                )
            return atom_indices
        if hydrogen_policy == 'include':
            # Native MolSys extraction keeps source order. Match it before
            # querying coordinates and radii, also for cospherical ties.
            # The mask above already sorts, and mesh_config keeps the request.
            if np.any(atom_indices[1:] < atom_indices[:-1]):
                return np.sort(atom_indices)
            return atom_indices
        raise ValueError("hydrogen_policy must be 'exclude' or 'include'")

    @classmethod
    def from_coordinates_and_radii(
        cls,
        coordinates,
        radii,
        atom_indices=None,
        epsilon=1e-6,
        *,
        triangulation_provider: Literal['scipy', 'trux'] = 'scipy',
        trux_tie_policy: Literal['strict', 'symbolic'] = 'strict',
    ):
        """Build a network directly from explicit coordinates and radii.

        Advanced constructor for synthetic and test systems: it bypasses
        ``molsysmt`` entirely (no molecular system, user-provided radii) and
        assembles the network from raw per-particle centers and radii. The
        primary path remains ``DelaunayFlowNetwork(molecular_system, ...)``.

        ``coordinates``, ``radii`` and ``epsilon`` may be PyUnitWizard
        quantities or bare numbers. As a constructor for synthetic systems it
        ingests bare values as **angstroms** (the toy-system domain convention)
        and converts them to the nm-internal representation; no deprecation
        warning is emitted here (the public Quantity contract applies to the
        query surface, e.g. ``get_topography``).

        The experimental ``triangulation_provider='trux'`` uses the installed
        ordinary T-Rux triangulator with the requested ``trux_tie_policy``.
        """
        instance = cls.__new__(cls)
        instance.molecular_system = None
        instance.selection = 'array'
        instance.structure_indices = 0
        epsilon = _angstrom_or_quantity_to_nm(epsilon)
        instance.epsilon = float(epsilon)
        instance.hydrogen_policy = 'provided_atoms'
        instance.radii_model = 'provided'
        instance.mesh_config = DFNDMeshConfig(
            selection='array',
            structure_indices=0,
            epsilon=epsilon,
            hydrogen_policy='provided_atoms',
            radii_model='provided',
            triangulation_provider=triangulation_provider,
            trux_tie_policy=trux_tie_policy,
        )
        coordinates = np.asarray(_angstrom_or_quantity_to_nm(coordinates), dtype=float)
        radii = np.asarray(_angstrom_or_quantity_to_nm(radii), dtype=float)
        if atom_indices is None:
            atom_indices = np.arange(coordinates.shape[0], dtype=int)
        instance._initialize_geometry(
            coordinates,
            radii,
            np.asarray(atom_indices, dtype=int),
        )
        instance._input_context = InputContext(
            coordinates=puw.quantity(instance.atom_coords, 'nm'),
            radii=puw.quantity(instance.atom_radii, 'nm'),
            atom_indices=instance.atom_indices_map,
            selection='array',
            structure_index=None,
            selection_syntax='explicit_indices',
            hydrogen_policy='provided_atoms',
            radii_model='provided',
        )
        return instance

    @classmethod
    def from_arrays(cls, coordinates, radii, atom_indices=None, epsilon=1e-6):
        """Build a network from explicit arrays.

        Deprecated compatibility alias for
        :meth:`from_coordinates_and_radii`.
        """
        warnings.warn(
            'DelaunayFlowNetwork.from_arrays(...) is deprecated; use '
            'from_coordinates_and_radii(...) for explicit coordinate/radius input.',
            FutureWarning,
            stacklevel=2,
        )
        return cls.from_coordinates_and_radii(
            coordinates,
            radii,
            atom_indices=atom_indices,
            epsilon=epsilon,
        )

    @attributed('geometry', route='native')
    def _initialize_geometry(self, atom_coords, atom_radii, atom_indices_map):
        self.atom_coords = immutable_array(np.asarray(atom_coords, dtype=float))
        self.atom_radii = immutable_array(np.asarray(atom_radii, dtype=float))
        self.atom_indices_map = immutable_array(np.asarray(atom_indices_map, dtype=int))

        if self.atom_coords.ndim != 2 or self.atom_coords.shape[1] != 3:
            raise ValueError('coordinates must have shape (n_atoms, 3)')
        if (
            self.atom_radii.ndim != 1
            or self.atom_radii.shape[0] != self.atom_coords.shape[0]
        ):
            raise ValueError('radii must have shape (n_atoms,)')
        if (
            self.atom_indices_map.ndim != 1
            or self.atom_indices_map.shape[0] != self.atom_coords.shape[0]
        ):
            raise ValueError('atom_indices must have shape (n_atoms,)')
        if self.atom_coords.shape[0] == 0:
            raise ValueError('DFND input contains no atoms.')
        if not np.all(np.isfinite(self.atom_coords)):
            raise ValueError('DFND input coordinates must be finite.')
        if not np.all(np.isfinite(self.atom_radii)):
            raise ValueError('DFND input atomic radii must be finite.')
        if np.any(self.atom_radii <= 0.0):
            raise ValueError('DFND input atomic radii must be positive.')
        if self.atom_coords.shape[0] < 4:
            raise ValueError(
                'Not enough atoms to build Delaunay triangulation (min 4).'
            )

        triangulation = None
        self._triangulation_info = None
        if self.mesh_config.triangulation_provider == 'trux':
            from ._trux import _receive_trux

            triangulation, self._triangulation_info = _receive_trux(
                self.atom_coords,
                self.atom_indices_map,
                self.mesh_config.trux_tie_policy,
            )
        geometry_identity = {
            'atom_indices': self.atom_indices_map,
            'atom_coordinates': self.atom_coords,
            'atom_radii': self.atom_radii,
            'mesh_config': self.mesh_config.to_dict(),
        }
        if self._triangulation_info is not None:
            geometry_identity['triangulation_provider_info'] = self._triangulation_info
        self.substrate_key = substrate_key(geometry_identity)
        self.mesh = DelaunayMesh(
            points=self.atom_coords,
            atom_radii=self.atom_radii,
            _triangulation=triangulation,
        ).freeze()
        self.tetra_atoms = self.mesh.simplices
        self.simplex_neighbors = self.mesh.neighbors
        self.n_tetrahedra = int(self.tetra_atoms.shape[0])

        tetra_coords = self.atom_coords[self.tetra_atoms]  # (T, 4, 3)
        tetra_radii = self.atom_radii[self.tetra_atoms]  # (T, 4)
        radius, centers, kind_code, r_apollonius4, apollonius4_valid = (
            tetrahedron_residence_radius_batch(tetra_coords, tetra_radii, self.epsilon)
        )
        self.tetra_residence = radius.astype(float)
        self.tetra_residence_centers = centers.astype(float)
        self.tetra_residence_kind = [
            _KIND_BY_CODE[code] if code >= 0 else 'none' for code in kind_code
        ]
        self.tetra_r_apollonius4 = r_apollonius4.astype(float)
        self.tetra_apollonius4_valid = apollonius4_valid.astype(bool)
        (
            solvent_volume,
            solvent_empty_fraction,
            solvent_occupied_fraction,
            solvent_n_samples,
        ) = tetrahedron_solvent_volume_estimate_batch(
            tetra_coords,
            tetra_radii,
            resolution=8,
            epsilon=self.epsilon,
        )
        self.tetra_volume_solvent_estimate = solvent_volume.astype(float)
        self.tetra_solvent_empty_fraction = solvent_empty_fraction.astype(float)
        self.tetra_solvent_occupied_fraction = solvent_occupied_fraction.astype(float)
        self.tetra_solvent_n_samples = solvent_n_samples.astype(int)

        # Per-(tet, face) sorted atom triples. The local face indices match the
        # mesh/SciPy neighbor convention (oriented simplex order); the gate is
        # order-invariant, so sorting the triple is safe.
        if triangulation is None:
            unique_faces, inverse = self._rebuild_face_table()
        else:
            faces = triangulation.faces
            self.face_ids_per_tet_face = faces.ids.astype(int)
            ids = self.face_ids_per_tet_face - 1
            self.face_atom_keys_per_tet_face = faces.vertices[ids].astype(int)
            # Keep the original lexicographic layout of the gate and intrusion batches.
            order = np.lexsort(faces.vertices.T[::-1])
            unique_faces = faces.vertices[order].astype(int)
            rank = np.empty(len(order), dtype=int)
            rank[order] = np.arange(len(order))
            inverse = rank[ids].ravel()

        # Gate once per UNIQUE face (each internal face is shared by two
        # tetrahedra), then scatter back to (tet, face). This also makes the two
        # sides of a shared face bit-identical.
        unique_gates, _gate_centers, _gate_kinds = face_gate_radius_batch(
            self.atom_coords[unique_faces], self.atom_radii[unique_faces], self.epsilon
        )
        self.face_r_gates_per_tet_face = unique_gates[inverse].reshape(
            self.n_tetrahedra, 4
        )

        # Gate per unique face (vestigial map kept for compatibility).
        self.unique_face_r_gates_map = {
            tuple(int(a) for a in unique_faces[i]): float(unique_gates[i])
            for i in range(unique_faces.shape[0])
        }

        # Unique mesh edges (1-simplices) with stable 1-based ids, in
        # first-appearance order. Edges are probe-independent geometry, used for
        # selection and for labelling the wireframe (an edge has no gate; it is
        # identified by its id and its two atoms).
        if triangulation is None:
            self._rebuild_edge_table()
        else:
            self.edge_ids_per_tet_edge = triangulation.edges.ids.astype(int)
            self.unique_edge_atoms_local = triangulation.edges.vertices.astype(int)
        self.n_edges = len(self.unique_edge_atoms_local)

        # Wet/dry edge graph: one undirected edge per internal face (ti < neighbor).
        neighbors = self.simplex_neighbors
        owner_index = np.arange(self.n_tetrahedra)[:, None]
        edge_mask = (neighbors != -1) & (owner_index < neighbors)
        rows, cols = np.nonzero(edge_mask)
        self.sources = rows.astype(int)
        self.targets = neighbors[rows, cols].astype(int)
        self.edge_weights = self.face_r_gates_per_tet_face[rows, cols].astype(float)
        self.edge_source_faces = cols.astype(int)
        if triangulation is None:
            self.edge_target_faces = np.array(
                [
                    int(np.where(self.simplex_neighbors[target] == source)[0][0])
                    for source, target in zip(
                        self.sources.tolist(), self.targets.tolist()
                    )
                ],
                dtype=int,
            )
        else:
            self.edge_target_faces = triangulation.neighbor_slots[rows, cols].astype(
                int
            )
        self.edge_faces = [
            (
                int(r),
                int(c),
                tuple(int(a) for a in self.face_atom_keys_per_tet_face[r, c]),
            )
            for r, c in zip(rows.tolist(), cols.tolist())
        ]
        self.face_intrusion_suspect_per_tet_face = _face_intrusion_flags(
            self.atom_coords,
            self.atom_radii,
            self.epsilon,
            unique_faces,
            inverse,
            self.mesh.oriented_simplices,
        )
        self._freeze_arrays()

    def _rebuild_face_table(self):
        slots = np.array(((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)))
        faces = self.mesh.oriented_simplices[:, slots]
        self.face_atom_keys_per_tet_face = np.sort(faces, axis=2)
        unique, first, inverse = np.unique(
            self.face_atom_keys_per_tet_face.reshape(-1, 3),
            axis=0,
            return_index=True,
            return_inverse=True,
        )
        order = np.argsort(first, kind='stable')
        rank = np.empty(len(unique), dtype=int)
        rank[order] = np.arange(len(unique))
        self.face_ids_per_tet_face = (rank[inverse] + 1).reshape(self.n_tetrahedra, 4)
        return unique, inverse.ravel()

    def _rebuild_edge_table(self):
        slots = np.array(((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)))
        pairs = np.sort(self.tetra_atoms[:, slots], axis=2)
        unique, first, inverse = np.unique(
            pairs.reshape(-1, 2),
            axis=0,
            return_index=True,
            return_inverse=True,
        )
        order = np.argsort(first, kind='stable')
        rank = np.empty(len(unique), dtype=int)
        rank[order] = np.arange(len(unique))
        self.edge_ids_per_tet_edge = (rank[inverse] + 1).reshape(self.n_tetrahedra, 6)
        # The row at one-based edge ID i holds its two local atom indices.
        self.unique_edge_atoms_local = unique[order]

    @staticmethod
    def _classify_component(n_external_links, n_resident_nodes):
        # Delegates to the single classification source (catalog, classify.py);
        # the cross-product part only -- ``percolating`` is applied where the
        # wall count is known (see classify_topology at the record-building site).
        return topology_family(n_external_links, n_resident_nodes >= 1)

    def _compute_query_states(
        self,
        probe_radius: float,
        residence_tolerance: float,
        permeability_tolerance: float,
        transit_policy: str,
        gate_intrusion_policy: str,
    ) -> _QueryStates:
        residence_slack = self.epsilon + residence_tolerance
        permeability_slack = self.epsilon + permeability_tolerance

        residence_delta = self.tetra_residence - probe_radius
        resident = residence_delta >= -residence_slack
        marginal_residence = np.abs(residence_delta) <= residence_slack

        face_delta = self.face_r_gates_per_tet_face - probe_radius
        face_permeable = face_delta >= -permeability_slack
        face_marginal = np.abs(face_delta) <= permeability_slack
        intrusion_suspect = self.face_intrusion_suspect_per_tet_face
        if gate_intrusion_policy == 'block_suspect':
            face_permeable = face_permeable & ~intrusion_suspect

        n_permeable_contacts = np.count_nonzero(face_permeable, axis=1).astype(int)
        connector_candidate = (~resident) & (n_permeable_contacts >= 2)
        if transit_policy == 'with_connectors':
            transit_connector = connector_candidate
        else:
            transit_connector = np.zeros(self.n_tetrahedra, dtype=bool)
        terminal_contact = (~resident) & (n_permeable_contacts == 1)
        if transit_policy == 'resident_only':
            terminal_contact = terminal_contact | connector_candidate
        finite_transit = resident | transit_connector

        return _QueryStates(
            residence_slack=float(residence_slack),
            permeability_slack=float(permeability_slack),
            residence_delta=residence_delta,
            resident=resident,
            marginal_residence=marginal_residence,
            face_delta=face_delta,
            face_permeable=face_permeable,
            face_marginal=face_marginal,
            intrusion_suspect=intrusion_suspect,
            n_permeable_contacts=n_permeable_contacts,
            connector_candidate=connector_candidate,
            transit_connector=transit_connector,
            terminal_contact=terminal_contact,
            finite_transit=finite_transit,
        )

    def _build_transit_edges(self, states: _QueryStates) -> _TransitEdges:
        # Canonical transit-edge decision: two transit nodes connected through one
        # shared face with both owner incidences admitted. Capacity is shared;
        # intrusion policy can distinguish owners. Marginality never adds a
        # second, stricter R_gate threshold.
        valid_edge_mask = (
            states.finite_transit[self.sources]
            & states.finite_transit[self.targets]
            & states.face_permeable[self.sources, self.edge_source_faces]
            & states.face_permeable[self.targets, self.edge_target_faces]
        )
        valid_sources = self.sources[valid_edge_mask]
        valid_targets = self.targets[valid_edge_mask]
        transit_edge_per_tet_face = np.zeros_like(
            states.face_permeable,
            dtype=bool,
        )
        transit_edge_per_tet_face[
            valid_sources, self.edge_source_faces[valid_edge_mask]
        ] = True
        transit_edge_per_tet_face[
            valid_targets, self.edge_target_faces[valid_edge_mask]
        ] = True

        return _TransitEdges(
            valid_edge_mask=valid_edge_mask,
            valid_sources=valid_sources,
            valid_targets=valid_targets,
            transit_edge_per_tet_face=transit_edge_per_tet_face,
        )

    def _build_tetrahedron_and_face_records(
        self,
        states: _QueryStates,
        transit_edges: _TransitEdges,
        probe_radius: float,
        gate_intrusion_policy: str,
    ) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
        face_records = []
        tetrahedron_records = []
        for tetrahedron_index in range(self.n_tetrahedra):
            permeable_count = int(states.n_permeable_contacts[tetrahedron_index])
            if permeable_count == 4:
                local_class = 'open'
            elif permeable_count == 0:
                local_class = 'sealed'
            else:
                local_class = 'coast'

            if states.resident[tetrahedron_index]:
                residence_state = 'resident'
                transit_role = 'resident_transit'
            elif states.transit_connector[tetrahedron_index]:
                residence_state = 'non_resident'
                transit_role = 'transit_connector'
            elif states.terminal_contact[tetrahedron_index]:
                residence_state = 'non_resident'
                transit_role = 'terminal_contact'
            else:
                residence_state = 'non_resident'
                transit_role = 'non_transit'

            flags = []
            if states.marginal_residence[tetrahedron_index] or np.any(
                states.face_marginal[tetrahedron_index]
            ):
                flags.append('marginal')

            tetrahedron_records.append(
                {
                    'tetrahedron_id': int(tetrahedron_index),
                    'atom_indices': [
                        int(self.atom_indices_map[index])
                        for index in self.tetra_atoms[tetrahedron_index]
                    ],
                    'local_atom_indices': [
                        int(index) for index in self.tetra_atoms[tetrahedron_index]
                    ],
                    'R_residence': float(self.tetra_residence[tetrahedron_index]),
                    'residence_candidate_kind': self.tetra_residence_kind[
                        tetrahedron_index
                    ],
                    'R_apollonius4': float(self.tetra_r_apollonius4[tetrahedron_index]),
                    'apollonius4_valid': bool(
                        self.tetra_apollonius4_valid[tetrahedron_index]
                    ),
                    'residence_margin': float(
                        self.tetra_residence[tetrahedron_index] - probe_radius
                    ),
                    'center': self.tetra_residence_centers[tetrahedron_index].tolist(),
                    'volume_topological': float(
                        self.mesh.simplex_volumes[tetrahedron_index]
                    ),
                    'volume_solvent_estimate': float(
                        self.tetra_volume_solvent_estimate[tetrahedron_index]
                    ),
                    'solvent_empty_fraction_estimate': float(
                        self.tetra_solvent_empty_fraction[tetrahedron_index]
                    ),
                    'solvent_occupied_fraction_estimate': float(
                        self.tetra_solvent_occupied_fraction[tetrahedron_index]
                    ),
                    'solvent_volume_n_samples': int(
                        self.tetra_solvent_n_samples[tetrahedron_index]
                    ),
                    'residence_state': residence_state,
                    'transit_role': transit_role,
                    'n_permeable_contacts': permeable_count,
                    'local_class': local_class,
                    'combined_class': (
                        f'{"wet" if states.resident[tetrahedron_index] else "dry"}'
                        f'_{local_class}'
                    ),
                    'flags': flags,
                }
            )

            for face_index in range(4):
                face_atoms_local = self.face_atom_keys_per_tet_face[tetrahedron_index][
                    face_index
                ]
                face_records.append(
                    {
                        'face_id': int(
                            self.face_ids_per_tet_face[tetrahedron_index, face_index]
                        ),
                        'owner_tetrahedron_id': int(tetrahedron_index),
                        'neighbor_tetrahedron_id': int(
                            self.simplex_neighbors[tetrahedron_index, face_index]
                        ),
                        'face_index': int(face_index),
                        'face_atoms_local': [int(index) for index in face_atoms_local],
                        'atom_indices': [
                            int(self.atom_indices_map[index])
                            for index in face_atoms_local
                        ],
                        'R_gate': float(
                            self.face_r_gates_per_tet_face[
                                tetrahedron_index, face_index
                            ]
                        ),
                        'gate_margin': float(
                            states.face_delta[tetrahedron_index, face_index]
                        ),
                        'effective_gate_margin': float(
                            states.face_delta[tetrahedron_index, face_index]
                            + states.permeability_slack
                        ),
                        'transit_edge': bool(
                            transit_edges.transit_edge_per_tet_face[
                                tetrahedron_index, face_index
                            ]
                        ),
                        'permeability_state': 'permeable'
                        if states.face_permeable[tetrahedron_index, face_index]
                        else 'non_permeable',
                        'flags': self._face_flags(
                            tetrahedron_index,
                            face_index,
                            states.face_marginal,
                            states.intrusion_suspect,
                            gate_intrusion_policy,
                        ),
                    }
                )
        return tetrahedron_records, face_records

    def _state_from_delta(self, value, threshold):
        delta = float(value) - float(threshold)
        if delta > self.epsilon:
            return True, 'open'
        if delta < -self.epsilon:
            return False, 'closed'
        return False, 'marginal'

    def _cluster_external_faces(self, external_faces):
        if not external_faces:
            return []

        edge_to_faces = {}
        for face_list_index, face_record in enumerate(external_faces):
            atoms = face_record['face_atoms_local']
            edges = (
                tuple(sorted((atoms[0], atoms[1]))),
                tuple(sorted((atoms[0], atoms[2]))),
                tuple(sorted((atoms[1], atoms[2]))),
            )
            for edge in edges:
                edge_to_faces.setdefault(edge, []).append(face_list_index)

        adjacency = [[] for _ in external_faces]
        for face_indices in edge_to_faces.values():
            for left_index, left in enumerate(face_indices):
                for right in face_indices[left_index + 1 :]:
                    adjacency[left].append(right)
                    adjacency[right].append(left)

        clusters = []
        visited = np.zeros(len(external_faces), dtype=bool)
        for start in range(len(external_faces)):
            if visited[start]:
                continue
            stack = [start]
            visited[start] = True
            cluster = []
            while stack:
                current = stack.pop()
                cluster.append(external_faces[current])
                for neighbor in adjacency[current]:
                    if not visited[neighbor]:
                        visited[neighbor] = True
                        stack.append(neighbor)
            clusters.append(cluster)
        return clusters

    @attributed('dfnd', route='native')
    def get_topography(
        self,
        probe_radius=1.4,
        min_size=0,
        transit_policy='with_connectors',
        gate_intrusion_policy='flag_only',
        residence_tolerance=0.0,
        permeability_tolerance=0.0,
        dry_adjacency='face',
        query=None,
        connectivity_policy='local_capacity',
        *,
        backend: Literal['auto', 'python', 'rust'] = 'auto',
        workers: int = 1,
    ):
        """Return DFND raw records and compatibility feature dictionaries.

        In shared_faces mode strict positive clearance defines local regions
        and their face patches. In local_capacity mode residence and permeability use an inclusive ``>=`` threshold, with the
        numerical ``epsilon`` applied *in favour of* resident/permeable so the
        equality case is robust to floating-point error. Physical tolerances
        (default 0.0, user-controllable) widen the threshold further to absorb
        structural flexibility / coordinate imprecision:

            permeable(F) = R_gate(F)      >= R_probe - epsilon - permeability_tolerance
            resident(T)  = R_residence(T) >= R_probe - epsilon - residence_tolerance

        Parameters
        ----------
        backend : {'auto', 'python', 'rust'}, default='auto'
            Clipping backend for strict shared-face queries. The default uses
            Rust when the ``topomt-dfnd-rust`` wheel is installed, and Python
            otherwise.
        workers : int, default=1
            Maximum Rust support workers for this query.
        """
        if backend not in ('auto', 'python', 'rust'):
            raise ValueError("backend must be 'auto', 'python', or 'rust'")
        workers = _worker_count(workers)
        if query is None:
            # Legacy scalar arguments are angstroms (or quantities); the query
            # stores the nm-internal values.
            query = DFNDQuery(
                probe_radius=_angstrom_or_quantity_to_nm(probe_radius),
                residence_tolerance=_angstrom_or_quantity_to_nm(residence_tolerance),
                permeability_tolerance=_angstrom_or_quantity_to_nm(
                    permeability_tolerance
                ),
                connectivity_policy=connectivity_policy,
                transit_policy=transit_policy,
                gate_intrusion_policy=gate_intrusion_policy,
                dry_adjacency=dry_adjacency,
            )
        elif not isinstance(query, DFNDQuery):
            raise TypeError('query must be a DFNDQuery')
        else:
            legacy_values = {
                'probe_radius': _angstrom_or_quantity_to_nm(probe_radius),
                'residence_tolerance': _angstrom_or_quantity_to_nm(residence_tolerance),
                'permeability_tolerance': _angstrom_or_quantity_to_nm(
                    permeability_tolerance
                ),
                'connectivity_policy': connectivity_policy,
                'transit_policy': transit_policy,
                'gate_intrusion_policy': gate_intrusion_policy,
                'dry_adjacency': dry_adjacency,
            }
            defaults = DFNDQuery().to_dict()
            configured = query.to_dict()

            def _differs(a, b):
                # Float-tolerant: legacy length args are converted to nm, which
                # introduces rounding (e.g. 1.4 * 0.1 != 0.14 exactly).
                try:
                    return not np.isclose(float(a), float(b))
                except (TypeError, ValueError):
                    return a != b

            conflicts = [
                name
                for name, value in legacy_values.items()
                if _differs(value, defaults[name]) and _differs(value, configured[name])
            ]
            if conflicts:
                raise ValueError(
                    'query conflicts with explicit arguments: ' + ', '.join(conflicts)
                )

        probe_radius = query.probe_radius
        if query.connectivity_policy != 'shared_faces':
            if backend == 'rust':
                raise ValueError(
                    "The Rust backend requires connectivity_policy='shared_faces'"
                )
            if workers != 1:
                raise ValueError('Multiple workers require the Rust backend')
        residence_tolerance = query.residence_tolerance
        permeability_tolerance = query.permeability_tolerance
        transit_policy = query.transit_policy
        gate_intrusion_policy = query.gate_intrusion_policy
        dry_adjacency = query.dry_adjacency
        if (
            isinstance(min_size, (bool, np.bool_))
            or not isinstance(min_size, (int, np.integer))
            or min_size < 0
        ):
            raise ValueError('min_size must be a non-negative integer')
        min_size = int(min_size)
        mesh_config = self.mesh_config.to_dict()
        query_parameters = query.to_dict()
        reporting = {'min_size': min_size}
        parameters = {
            **mesh_config,
            **query_parameters,
            'epsilon_length': self.epsilon,
            'min_size': min_size,
            'mesh_config': mesh_config,
            'query': query_parameters,
            'reporting': reporting,
            'substrate_key': self.substrate_key,
        }
        if getattr(self, '_triangulation_info', None) is not None:
            parameters['triangulation_provider_info'] = dict(self._triangulation_info)
        parameters['result_key'] = result_key(
            {'substrate_key': self.substrate_key},
            query_parameters,
        )

        states = self._compute_query_states(
            probe_radius,
            residence_tolerance,
            permeability_tolerance,
            transit_policy,
            gate_intrusion_policy,
        )
        strict = None
        contacts = _DryContacts() if dry_adjacency == 'positive_area' else None
        if query.connectivity_policy == 'shared_faces':
            strict = shared.build_region_graph(
                self,
                probe_radius,
                backend=backend,
                workers=workers,
                dry_contacts=contacts,
            )
            states = shared.physical_states(self, states, strict)
        transit_edges = self._build_transit_edges(states)

        permeability_slack = states.permeability_slack
        resident = states.resident
        face_permeable = states.face_permeable
        n_permeable_contacts = states.n_permeable_contacts
        transit_connector = states.transit_connector
        finite_transit = states.finite_transit
        valid_edge_mask = transit_edges.valid_edge_mask
        valid_sources = transit_edges.valid_sources
        valid_targets = transit_edges.valid_targets

        if strict is not None:
            nodes_by_label = {
                c['id']: c['tetrahedron_ids'] for c in strict['components']
            }
        else:
            adjacency = scientific_call(
                'scipy',
                coo_matrix,
                (
                    np.ones(valid_sources.shape[0], dtype=np.int8),
                    (valid_sources.astype(int), valid_targets.astype(int)),
                ),
                shape=(self.n_tetrahedra, self.n_tetrahedra),
            )
            _n_components, labels = scientific_call(
                'scipy', connected_components, adjacency, directed=False
            )

            transit_nodes = np.where(finite_transit)[0]
            nodes_by_label = {}
            for node in transit_nodes:
                nodes_by_label.setdefault(int(labels[node]), []).append(int(node))

        tetrahedron_records, face_records = self._build_tetrahedron_and_face_records(
            states,
            transit_edges,
            probe_radius,
            gate_intrusion_policy,
        )

        strict_openings = {}
        if strict is not None:
            strict_openings = shared.opening_faces(strict, face_records)
            face_patches = {}
            for patch in strict['patches']:
                face_patches.setdefault(tuple(patch['atom_indices']), []).append(
                    patch['id']
                )
            for face_record in face_records:
                carrier = tuple(sorted(face_record['atom_indices']))
                face_record['patch_ids'] = face_patches.get(carrier, [])
            for cell, record in zip(strict['cells'], tetrahedron_records):
                record['region_ids'] = cell['region_ids']
                record['region_rule'] = cell['rule']
                if cell['rule'] == 'flat':
                    record['transit_role'] = 'flat'
                    record['residence_state'] = 'no_volume'

        wet_components = []
        residence_regions = []
        external_links = []
        pockets = []
        voids = []
        channels = []
        surface_concavities = []
        nonresident_passages = []
        degenerate_subprobes = []
        percolatings = []
        compatibility_records = []

        for component_index, (_label, nodes) in enumerate(
            sorted(nodes_by_label.items()), start=1
        ):
            graph_label = int(_label)
            node_set = set(nodes)
            resident_nodes = [node for node in nodes if resident[node]]
            connector_nodes = [node for node in nodes if transit_connector[node]]
            open_resident_nodes = [
                node for node in resident_nodes if int(n_permeable_contacts[node]) == 4
            ]

            strict_component = None
            if strict is not None:
                strict_component = strict['components'][graph_label - 1]
                external_face_clusters = strict_openings.get(graph_label, [])
            else:
                external_face_records = []
                seen_external_face_ids = set()
                for node in nodes:
                    for face_index in range(4):
                        if (
                            int(self.simplex_neighbors[node, face_index]) == -1
                            and face_permeable[node, face_index]
                        ):
                            face_id = int(self.face_ids_per_tet_face[node, face_index])
                            if face_id in seen_external_face_ids:
                                continue
                            seen_external_face_ids.add(face_id)
                            face_atoms_local = self.face_atom_keys_per_tet_face[node][
                                face_index
                            ]
                            external_face_records.append(
                                {
                                    'tetrahedron_id': int(node),
                                    'face_index': int(face_index),
                                    'face_id': face_id,
                                    'face_atoms_local': tuple(
                                        int(index) for index in face_atoms_local
                                    ),
                                    'atom_indices': [
                                        int(self.atom_indices_map[index])
                                        for index in face_atoms_local
                                    ],
                                    'R_gate': float(
                                        self.face_r_gates_per_tet_face[node, face_index]
                                    ),
                                }
                            )

                external_face_clusters = self._cluster_external_faces(
                    external_face_records
                )
            component_external_link_ids = []
            for link_offset, cluster in enumerate(external_face_clusters, start=1):
                link_id = len(external_links) + 1
                component_external_link_ids.append(link_id)
                cluster_faces = [record['face_atoms_local'] for record in cluster]
                external_links.append(
                    {
                        'external_link_id': link_id,
                        'component_id': component_index,
                        'local_link_id': link_offset,
                        'face_ids': [record['face_id'] for record in cluster],
                        'tetrahedron_ids': sorted(
                            {record['tetrahedron_id'] for record in cluster}
                        ),
                        'faces': [
                            list(record['face_atoms_local']) for record in cluster
                        ],
                        'external_link_support_key': external_link_support_key(
                            [record['atom_indices'] for record in cluster]
                        ),
                        'atom_indices': sorted(
                            {
                                atom
                                for record in cluster
                                for atom in record['atom_indices']
                            }
                        ),
                        'area_geometric': mouth_area_from_faces(
                            cluster_faces, self.atom_coords
                        ),
                        'R_gate_min': float(
                            min(record['R_gate'] for record in cluster)
                        ),
                        'R_gate_mean': float(
                            np.mean([record['R_gate'] for record in cluster])
                        ),
                        'R_gate_max': float(
                            max(record['R_gate'] for record in cluster)
                        ),
                        'flags': [],
                    }
                )

                if strict_component is not None:
                    link = external_links[-1]
                    link['patch_ids'] = [face['patch_id'] for face in cluster]
                    link['opening_id'] = cluster[0]['opening_id']
                    link['external_link_support_key'] = patch_support_key(
                        sorted(
                            (sorted(f['atom_indices']), f['witness_nm'])
                            for f in cluster
                        )
                    )
                    # The triangle area is a carrier quantity. An area of the
                    # curved free opening has not been integrated.
                    link['area_geometric'] = None

            n_external_links = len(component_external_link_ids)
            # Walls = non-permeable boundary faces of the component (faces whose other
            # side is OCEAN or another component). A resident component with zero walls
            # has every boundary carrier face admitted -> percolating. Physical
            # hull patches and all-atom path evidence are separate observations.
            n_wall_faces = 0
            component_ports = None
            if strict_component is not None:
                component_ports = {
                    (
                        strict['nodes'][i]['tetrahedron_id'],
                        tuple(strict['patches'][p]['atom_indices']),
                    )
                    for i in strict_component['region_ids']
                    for p in strict['nodes'][i]['patch_ids']
                }
                open_resident_nodes = [
                    node
                    for node in resident_nodes
                    if all(
                        (
                            node,
                            tuple(sorted(int(self.atom_indices_map[i]) for i in face)),
                        )
                        in component_ports
                        for face in self.face_atom_keys_per_tet_face[node]
                    )
                ]
            for node in nodes:
                for face_index in range(4):
                    neighbor = int(self.simplex_neighbors[node, face_index])
                    is_boundary = neighbor == -1 or neighbor not in node_set
                    admitted = face_permeable[node, face_index]
                    if component_ports is not None:
                        source_face = tuple(
                            sorted(
                                int(self.atom_indices_map[i])
                                for i in self.face_atom_keys_per_tet_face[node][
                                    face_index
                                ]
                            )
                        )
                        admitted = (node, source_face) in component_ports
                    if is_boundary and not admitted:
                        n_wall_faces += 1
            # Single source of truth: the catalog classifier derives the family
            # from the grounded signature; the kernel no longer assigns it inline.
            family = classify_topology(
                n_external_links, len(resident_nodes), n_wall_faces
            )
            atom_indices = sorted(
                {
                    int(self.atom_indices_map[atom_index])
                    for node in nodes
                    for atom_index in self.tetra_atoms[node]
                }
            )
            tetrahedron_support = canonical_tetrahedron_support(
                [self.atom_indices_map[self.tetra_atoms[node]] for node in nodes]
            )
            component_support_key = (
                strict_component['support_key']
                if strict_component is not None
                else support_key(tetrahedron_support)
            )
            component_context_key = component_key(
                parameters['result_key'], 'wet', component_support_key
            )
            volume_topological_transit = float(np.sum(self.mesh.simplex_volumes[nodes]))
            volume_topological_resident = (
                float(np.sum(self.mesh.simplex_volumes[resident_nodes]))
                if resident_nodes
                else 0.0
            )
            volume_solvent_estimate = (
                float(np.sum(self.tetra_volume_solvent_estimate[resident_nodes]))
                if resident_nodes
                else 0.0
            )
            component_edge_mask = (
                valid_edge_mask
                & np.isin(self.sources, nodes)
                & np.isin(self.targets, nodes)
            )
            physical_gate_margins = (
                self.edge_weights[component_edge_mask] - probe_radius
            )
            effective_gate_margins = physical_gate_margins + permeability_slack
            path_gate_margin_min = (
                float(np.min(physical_gate_margins))
                if physical_gate_margins.size
                else None
            )
            path_effective_gate_margin_min = (
                float(np.min(effective_gate_margins))
                if effective_gate_margins.size
                else None
            )
            # Compatibility alias: historically path_capacity_min was R_gate-R_probe.
            path_capacity_min = path_gate_margin_min

            component_record = {
                'id': component_index,
                'graph_label': graph_label,
                'support_key': component_support_key,
                'component_key': component_context_key,
                'tetrahedron_support': tetrahedron_support,
                'family': family,
                'tetrahedron_ids': nodes,
                'resident_tetrahedron_ids': resident_nodes,
                'transit_connector_tetrahedron_ids': connector_nodes,
                'atom_indices': atom_indices,
                'n_nodes': len(nodes),
                'include_in_compatibility_view': not min_size or len(nodes) >= min_size,
                'n_resident_nodes': len(resident_nodes),
                'n_transit_connector_nodes': len(connector_nodes),
                'n_external_links': n_external_links,
                'external_link_ids': component_external_link_ids,
                'n_wall_faces': n_wall_faces,
                'has_residence': bool(resident_nodes),
                'n_open_resident_nodes': len(open_resident_nodes),
                'has_open_interior': bool(open_resident_nodes),
                'volume_topological_transit': volume_topological_transit,
                'volume_topological_resident': volume_topological_resident,
                'volume_solvent_estimate': volume_solvent_estimate,
                'path_capacity_min': path_capacity_min,
                'path_gate_margin_min': path_gate_margin_min,
                'path_effective_gate_margin_min': path_effective_gate_margin_min,
                'center': _component_center(
                    self.atom_coords,
                    self.tetra_atoms,
                    self.mesh.simplex_volumes,
                    nodes,
                ).tolist(),
                'flags': [],
            }
            if family in {
                fam.SURFACE_CONCAVITY,
                fam.NONRESIDENT_PASSAGE,
                fam.DEGENERATE_SUBPROBE,
            }:
                component_record['flags'].append('provisional')
            if connector_nodes:
                component_record['flags'].append('contains_transit_connector')

            if strict_component is not None:
                component_record.update(
                    region_ids=strict_component['region_ids'],
                    n_nodes=len(strict_component['region_ids']),
                    n_resident_nodes=len(strict_component['region_ids']),
                    n_carrier_tetrahedra=len(nodes),
                    carrier_support_key=strict_component['carrier_support_key'],
                    volume_solvent_estimate=None,
                    path_capacity_min=None,
                    path_gate_margin_min=None,
                    path_effective_gate_margin_min=None,
                )
                strict_component['component_key'] = component_context_key
            wet_components.append(component_record)

            if resident_nodes:
                residence_regions.append(
                    {
                        'residence_region_id': len(residence_regions) + 1,
                        'component_id': component_index,
                        'tetrahedron_ids': resident_nodes,
                        'transit_connector_tetrahedron_ids': connector_nodes,
                        'volume_topological_resident': volume_topological_resident,
                        'volume_solvent_estimate': component_record[
                            'volume_solvent_estimate'
                        ],
                        'flags': [],
                    }
                )

            if strict_component is not None:
                residence_regions[-1]['region_ids'] = strict_component['region_ids']

            compatibility_record = {
                'id': component_index,
                'graph_label': graph_label,
                'support_key': component_support_key,
                'component_key': component_context_key,
                'tetrahedron_support': tetrahedron_support,
                'family': family,
                'include_in_compatibility_view': not min_size or len(nodes) >= min_size,
                'tetrahedron_indices': nodes,
                'transit_indices': nodes,
                'resident_tetrahedron_indices': resident_nodes,
                'transit_connector_tetrahedron_indices': connector_nodes,
                'atom_indices': atom_indices,
                'center': np.asarray(component_record['center'], dtype=float),
                'n_wall_faces': n_wall_faces,
                'volume_topological_resident': volume_topological_resident,
                'volume_solvent_estimate': volume_solvent_estimate,
                'n_mouths': n_external_links,
                'mouth_area': None
                if strict_component is not None
                else float(
                    sum(
                        external_links[link_id - 1]['area_geometric']
                        for link_id in component_external_link_ids
                    )
                ),
                'mouths': [
                    external_links[link_id - 1]
                    for link_id in component_external_link_ids
                ],
                'mouth_face_clusters': [
                    external_links[link_id - 1]['faces']
                    for link_id in component_external_link_ids
                ],
                'flags': list(component_record['flags']),
            }

            if strict_component is not None:
                compatibility_record['region_ids'] = strict_component['region_ids']
                compatibility_record['carrier_support_key'] = strict_component[
                    'carrier_support_key'
                ]
                compatibility_record['volume_solvent_estimate'] = None
            compatibility_records.append(compatibility_record)

            include_in_compatibility_view = not min_size or len(nodes) >= min_size
            if include_in_compatibility_view:
                if family == fam.VOID:
                    voids.append(compatibility_record)
                elif family == fam.POCKET:
                    pockets.append(compatibility_record)
                elif family == fam.CHANNEL:
                    channels.append(compatibility_record)
                elif family == fam.SURFACE_CONCAVITY:
                    surface_concavities.append(compatibility_record)
                elif family == fam.NONRESIDENT_PASSAGE:
                    nonresident_passages.append(compatibility_record)
                elif family == fam.PERCOLATING:
                    percolatings.append(compatibility_record)
                else:
                    degenerate_subprobes.append(compatibility_record)

        wet_components.sort(key=component_sort_key)
        wet_id_map = {}
        for component_index, record in enumerate(wet_components):
            old_id = int(record['id'])
            new_id = component_index + 1
            wet_id_map[old_id] = new_id
            record['id'] = new_id
            record['component_index'] = component_index
            record['node_count_rank'] = new_id
            record['size_rank'] = new_id

        wet_key_by_id = {
            record['id']: record['component_key'] for record in wet_components
        }
        for link in external_links:
            link['component_id'] = wet_id_map[int(link['component_id'])]
            link['component_key'] = wet_key_by_id[link['component_id']]
            link['external_link_key'] = external_link_key(
                link['component_key'], link['external_link_support_key']
            )
            if strict is not None:
                opening = strict['openings'][link['opening_id'] - 1]
                opening['external_link_key'] = link['external_link_key']
                opening['external_link_id'] = link['external_link_id']
        for region in residence_regions:
            region['component_id'] = wet_id_map[int(region['component_id'])]
            region['component_key'] = wet_key_by_id[region['component_id']]
        external_link_keys_by_component = {
            record['id']: [] for record in wet_components
        }
        for link in external_links:
            external_link_keys_by_component[link['component_id']].append(
                link['external_link_key']
            )
        for record in wet_components:
            record['external_link_keys'] = external_link_keys_by_component[record['id']]
        for record in compatibility_records:
            old_id = int(record['id'])
            new_id = wet_id_map[old_id]
            record['id'] = new_id
            record['component_index'] = new_id - 1
            record['node_count_rank'] = new_id
            record['size_rank'] = new_id

        for family_records in (
            pockets,
            voids,
            channels,
            surface_concavities,
            nonresident_passages,
            percolatings,
            degenerate_subprobes,
        ):
            family_records.sort(
                key=lambda record: (
                    -len(record['tetrahedron_indices']),
                    record['support_key'],
                )
            )

        dry_mask = ~finite_transit
        if strict is not None:
            dry_mask &= np.array([c['rule'] != 'flat' for c in strict['cells']])
        dry_components = self._build_dry_components(
            dry_mask,
            face_permeable,
            min_size,
            dry_adjacency=dry_adjacency,
            contacts=contacts,
        )
        for record in dry_components:
            record['component_key'] = component_key(
                parameters['result_key'], 'dry', record['support_key']
            )
        dry_components.sort(key=component_sort_key)
        for component_index, record in enumerate(dry_components):
            new_id = component_index + 1
            record['id'] = new_id
            record['component_index'] = component_index
            record['node_count_rank'] = new_id
            record['size_rank'] = new_id
        dry_key_by_id = {
            record['id']: record['component_key'] for record in dry_components
        }
        if contacts is None:
            dry_interfaces = self._build_dry_interfaces(
                dry_components, dry_mask, face_permeable
            )
        else:
            dry_interfaces = contacts.interfaces
            owners = {
                node: bank['id']
                for bank in dry_components
                for node in bank['tetrahedron_indices']
            }
            for interface in dry_interfaces:
                interface['dry_component_id'] = owners[interface['tetrahedron_id']]
        for interface in dry_interfaces:
            interface['dry_component_key'] = dry_key_by_id[
                interface['dry_component_id']
            ]
            target_id = interface['target_dry_component_id']
            interface['target_dry_component_key'] = (
                dry_key_by_id[target_id] if target_id is not None else None
            )
        self._assign_face_depths(
            dry_components, dry_interfaces, separate=contacts is not None
        )
        dry_motifs = self._build_dry_motifs(dry_components, dry_interfaces)
        for motif in dry_motifs:
            motif['dry_component_key'] = dry_key_by_id[motif['dry_component_id']]
            motif['motif_key'] = motif_key(
                motif['dry_component_key'],
                motif['motif_type'],
                motif['motif_support_key'],
            )
        dry_motifs_by_component = {record['id']: [] for record in dry_components}
        for motif in dry_motifs:
            dry_motifs_by_component[motif['dry_component_id']].append(motif)
        for record in dry_components:
            component_motifs = dry_motifs_by_component[record['id']]
            record['dry_motif_ids'] = [
                motif['dry_motif_id'] for motif in component_motifs
            ]
            record['motif_keys'] = [motif['motif_key'] for motif in component_motifs]

        # Edge records (probe-independent): stable id + the two atoms + incident
        # tetrahedra. An edge has no gate; it is identified by id and atoms.
        edge_tetrahedra: dict[int, set] = {}
        for tetrahedron_index in range(self.n_tetrahedra):
            for local_edge in range(6):
                edge_id = int(self.edge_ids_per_tet_edge[tetrahedron_index, local_edge])
                edge_tetrahedra.setdefault(edge_id, set()).add(tetrahedron_index)
        edge_records = []
        for edge_id in range(1, self.n_edges + 1):
            a_local, b_local = self.unique_edge_atoms_local[edge_id - 1]
            a_local = int(a_local)
            b_local = int(b_local)
            edge_records.append(
                {
                    'edge_id': edge_id,
                    'atom_indices': [
                        int(self.atom_indices_map[a_local]),
                        int(self.atom_indices_map[b_local]),
                    ],
                    'local_atom_indices': [a_local, b_local],
                    'tetrahedron_ids': sorted(edge_tetrahedra.get(edge_id, set())),
                    'length': float(
                        np.linalg.norm(
                            self.atom_coords[a_local] - self.atom_coords[b_local]
                        )
                    ),
                }
            )

        return {
            'raw': {
                'schema_version': 'dfnd.raw.nm.v2'
                if strict is None
                else 'dfnd.raw.shared_faces.nm.v1',
                **({'region_graph': strict} if strict is not None else {}),
                'boundary_connectivity': (
                    shared.physical_boundary(
                        strict, external_links, parameters, query.physical_boundary
                    )
                    if strict is not None
                    else compute_boundary_connectivity(
                        self, wet_components, query, parameters['result_key']
                    )
                ),
                'units': {
                    'length': 'nm',
                    'area': 'nm**2',
                    'volume': 'nm**3',
                    'coordinates': 'nm',
                    'R_residence': 'nm',
                    'R_gate': 'nm',
                    'probe_radius': 'nm',
                    'epsilon': 'nm',
                },
                'parameters': parameters,
                'tetrahedra': tetrahedron_records,
                'faces': face_records,
                'edges': edge_records,
                'wet_components': wet_components,
                'residence_regions': residence_regions,
                'external_links': external_links,
                'dry_interfaces': dry_interfaces,
                'dry_motifs': dry_motifs,
                'flags': [],
            },
            'wet': {
                'pockets': pockets,
                'voids': voids,
                'channels': channels,
                'surface_concavities': surface_concavities,
                'nonresident_passages': nonresident_passages,
                'degenerate_subprobes': degenerate_subprobes,
                'percolatings': percolatings,
            },
            'dry': {
                'core': dry_components[0] if dry_components else None,
                'islands': dry_components[1:] if len(dry_components) > 1 else [],
                'components': dry_components,
                'interfaces': dry_interfaces,
                'motifs': dry_motifs,
            },
        }

    def _face_flags(
        self,
        tetrahedron_index,
        face_index,
        face_marginal,
        intrusion_suspect,
        gate_intrusion_policy,
    ):
        flags = []
        if face_marginal[tetrahedron_index, face_index]:
            flags.append('marginal')
        if intrusion_suspect[tetrahedron_index, face_index]:
            flags.append('intrusion_suspect')
            if gate_intrusion_policy == 'block_suspect':
                flags.append('blocked_by_intrusion_policy')
        return flags

    def _build_dry_interfaces(self, dry_components, dry_mask, face_permeable):
        component_id_by_node = {}
        for component in dry_components:
            for node in component['tetrahedron_indices']:
                component_id_by_node[int(node)] = int(component['id'])

        dry_interfaces = []
        for tetrahedron_index in sorted(component_id_by_node):
            component_id = component_id_by_node[tetrahedron_index]
            for face_index, neighbor in enumerate(
                self.simplex_neighbors[tetrahedron_index]
            ):
                neighbor = int(neighbor)
                is_permeable = bool(face_permeable[tetrahedron_index, face_index])
                if neighbor >= 0 and dry_mask[neighbor] and not is_permeable:
                    continue

                if neighbor == -1:
                    interface_kind = (
                        'hull_permeable' if is_permeable else 'hull_blocked'
                    )
                    target_component_id = None
                    target_tetrahedron_id = None
                    target_residence_state = 'ocean'
                elif dry_mask[neighbor]:
                    interface_kind = 'dry_permeable_contact'
                    target_component_id = component_id_by_node.get(neighbor)
                    target_tetrahedron_id = neighbor
                    target_residence_state = 'non_resident'
                else:
                    target_component_id = None
                    target_tetrahedron_id = neighbor
                    if np.count_nonzero(face_permeable[neighbor]) >= 2:
                        target_residence_state = 'resident_or_transit'
                        interface_kind = 'transit_contact'
                    else:
                        target_residence_state = 'resident'
                        interface_kind = 'resident_wall'

                face_atoms_local = self.face_atom_keys_per_tet_face[tetrahedron_index][
                    face_index
                ]
                dry_interfaces.append(
                    {
                        'dry_interface_id': len(dry_interfaces) + 1,
                        'dry_component_id': component_id,
                        'tetrahedron_id': int(tetrahedron_index),
                        'face_index': int(face_index),
                        'face_id': int(
                            self.face_ids_per_tet_face[
                                tetrahedron_index,
                                face_index,
                            ]
                        ),
                        'face_atoms_local': [int(atom) for atom in face_atoms_local],
                        'atom_indices': [
                            int(self.atom_indices_map[atom])
                            for atom in face_atoms_local
                        ],
                        'neighbor_tetrahedron_id': target_tetrahedron_id,
                        'target_dry_component_id': target_component_id,
                        'target_residence_state': target_residence_state,
                        'interface_kind': interface_kind,
                        'R_gate': float(
                            self.face_r_gates_per_tet_face[
                                tetrahedron_index,
                                face_index,
                            ]
                        ),
                        'permeability_state': (
                            'permeable' if is_permeable else 'non_permeable'
                        ),
                        'touches_hull': bool(neighbor == -1),
                        'touches_ocean': bool(neighbor == -1 and is_permeable),
                        'flags': [],
                    }
                )
        return dry_interfaces

    def _assign_face_depths(self, dry_components, dry_interfaces, *, separate=False):
        interfaces_by_component = {}
        for interface in dry_interfaces:
            component_id = int(interface['dry_component_id'])
            interfaces_by_component.setdefault(component_id, []).append(interface)

        for component in dry_components:
            nodes = [int(node) for node in component['tetrahedron_indices']]
            node_set = set(nodes)
            adjacency = {node: set() for node in nodes}
            for edge in component['dry_edges']:
                source = int(edge['source_tetrahedron_id'])
                target = int(edge['target_tetrahedron_id'])
                if source in node_set and target in node_set:
                    adjacency[source].add(target)
                    adjacency[target].add(source)

            component_interfaces = interfaces_by_component.get(int(component['id']), [])
            boundary_nodes = sorted(
                {int(interface['tetrahedron_id']) for interface in component_interfaces}
            )
            if separate:
                shores = {
                    r['tetrahedron_id']
                    for r in component_interfaces
                    if r['interface_kind'] == 'shore'
                }
                hull = {
                    r['tetrahedron_id']
                    for r in component_interfaces
                    if r['touches_hull']
                }
                wet_depth = _hop_depths(adjacency, shores)
                hull_depth = _hop_depths(adjacency, hull)
                component['wet_depth_by_tetrahedron'] = wet_depth
                component['hull_depth_by_tetrahedron'] = hull_depth
                depths = {
                    i: min(
                        (d for d in (wet_depth[i], hull_depth[i]) if d is not None),
                        default=None,
                    )
                    for i in nodes
                }
            else:
                depths = _hop_depths(adjacency, boundary_nodes)

            finite_depths = [depth for depth in depths.values() if depth is not None]
            component['dry_interface_ids'] = [
                int(interface['dry_interface_id']) for interface in component_interfaces
            ]
            component['dry_boundary_tetrahedron_ids'] = boundary_nodes
            component['face_depth_by_tetrahedron'] = depths
            component['face_depth_min'] = min(finite_depths) if finite_depths else None
            component['face_depth_max'] = max(finite_depths) if finite_depths else None
            component['face_depth_mean'] = (
                float(np.mean(finite_depths)) if finite_depths else None
            )

    def _build_dry_motifs(self, dry_components, dry_interfaces):
        interfaces_by_component = {}
        for interface in dry_interfaces:
            component_id = int(interface['dry_component_id'])
            interfaces_by_component.setdefault(component_id, []).append(interface)

        dry_motifs = []
        for component in dry_components:
            component_id = int(component['id'])
            depth_by_node = {
                int(node): depth
                for node, depth in component['face_depth_by_tetrahedron'].items()
            }
            component_interfaces = interfaces_by_component.get(component_id, [])

            boundary_nodes = sorted(
                {int(interface['tetrahedron_id']) for interface in component_interfaces}
            )
            if boundary_nodes:
                dry_motifs.append(
                    self._dry_motif_record(
                        dry_motifs,
                        component_id,
                        'dry_boundary_shell',
                        boundary_nodes,
                        component_interfaces,
                        None,
                    )
                )

            ocean_interfaces = [
                interface
                for interface in component_interfaces
                if interface['touches_ocean']
            ]
            ocean_nodes = sorted(
                {int(interface['tetrahedron_id']) for interface in ocean_interfaces}
            )
            if ocean_nodes:
                dry_motifs.append(
                    self._dry_motif_record(
                        dry_motifs,
                        component_id,
                        'dry_ocean_exposed_shell',
                        ocean_nodes,
                        ocean_interfaces,
                        None,
                    )
                )

            lining_interfaces = [
                interface
                for interface in component_interfaces
                if interface['interface_kind']
                in {'resident_wall', 'transit_contact', 'shore'}
            ]
            lining_nodes = sorted(
                {int(interface['tetrahedron_id']) for interface in lining_interfaces}
            )
            if lining_nodes:
                dry_motifs.append(
                    self._dry_motif_record(
                        dry_motifs,
                        component_id,
                        'dry_resident_lining',
                        lining_nodes,
                        lining_interfaces,
                        None,
                    )
                )

            finite_depths = [
                depth for depth in depth_by_node.values() if depth is not None
            ]
            if finite_depths:
                max_depth = max(finite_depths)
                if max_depth > 0:
                    core_nodes = sorted(
                        node
                        for node, depth in depth_by_node.items()
                        if depth == max_depth
                    )
                    dry_motifs.append(
                        self._dry_motif_record(
                            dry_motifs,
                            component_id,
                            'dry_core_candidate',
                            core_nodes,
                            [],
                            max_depth,
                        )
                    )
        return dry_motifs

    def _dry_motif_record(
        self,
        dry_motifs,
        component_id,
        motif_type,
        tetrahedron_ids,
        interfaces,
        face_depth,
    ):
        atom_indices = sorted(
            {
                int(self.atom_indices_map[atom_index])
                for node in tetrahedron_ids
                for atom_index in self.tetra_atoms[node]
            }
        )
        tetrahedron_support = canonical_tetrahedron_support(
            [self.atom_indices_map[self.tetra_atoms[node]] for node in tetrahedron_ids]
        )
        return {
            'dry_motif_id': len(dry_motifs) + 1,
            'dry_component_id': int(component_id),
            'motif_type': motif_type,
            'motif_support_key': support_key(tetrahedron_support),
            'tetrahedron_support': tetrahedron_support,
            'tetrahedron_ids': [int(node) for node in tetrahedron_ids],
            'atom_indices': atom_indices,
            'dry_interface_ids': [
                int(interface['dry_interface_id']) for interface in interfaces
            ],
            'face_depth': None if face_depth is None else int(face_depth),
            'flags': ['candidate'],
        }

    def _dry_face_edges(
        self, dry_mask: np.ndarray, face_permeable: np.ndarray
    ) -> list[dict[str, Any]]:
        """Collect blocked dry-dry faces in source-cell and local-face order."""
        # Face-neighbor pairs already follow source row and face slot order.
        sources, targets = self.sources, self.targets
        source_faces, target_faces = self.edge_source_faces, self.edge_target_faces
        blocked = (
            dry_mask[sources]
            & dry_mask[targets]
            & ~face_permeable[sources, source_faces]
            & ~face_permeable[targets, target_faces]
        )
        sources, targets, source_faces, target_faces = (
            rows[blocked] for rows in (sources, targets, source_faces, target_faces)
        )
        face_ids = self.face_ids_per_tet_face[sources, source_faces].tolist()
        face_atoms = self.face_atom_keys_per_tet_face[sources, source_faces].tolist()
        return [
            {
                'source_tetrahedron_id': source,
                'target_tetrahedron_id': target,
                'source_face_index': source_face,
                'target_face_index': target_face,
                'face_id': face_id,
                'face_atoms_local': atoms,
            }
            for source, target, source_face, target_face, face_id, atoms in zip(
                sources.tolist(),
                targets.tolist(),
                source_faces.tolist(),
                target_faces.tolist(),
                face_ids,
                face_atoms,
                strict=True,
            )
        ]

    def _build_dry_components(
        self, dry_mask, face_permeable, min_size, dry_adjacency='face', *, contacts=None
    ):
        if dry_adjacency == 'positive_area' and contacts is not None:
            dry_edges = contacts.edges
        elif dry_adjacency in {'face', 'edge', 'vertex'}:
            dry_edges = self._dry_face_edges(dry_mask, face_permeable)
        else:
            raise ValueError('Invalid dry_adjacency or missing strict contacts')

        # Edges of the dry-tetrahedron graph driving connected-components.
        # 'face': only non-permeable shared faces -- the transit filter.
        # 'edge': any pair of dry tetrahedra sharing a Delaunay edge (atoms a-b).
        # 'vertex': any pair sharing a single atom.
        # No permeability filter on edge/vertex (DFND has no edge/vertex
        # permeability defined); each mode is strictly looser than the previous.
        sources = [edge['source_tetrahedron_id'] for edge in dry_edges]
        targets = [edge['target_tetrahedron_id'] for edge in dry_edges]

        if dry_adjacency in {'edge', 'vertex'}:
            buckets: dict[int, list[int]] = {}
            if dry_adjacency == 'edge':
                for tetrahedron_index in range(self.n_tetrahedra):
                    if not dry_mask[tetrahedron_index]:
                        continue
                    for local_edge in range(self.edge_ids_per_tet_edge.shape[1]):
                        eid = int(
                            self.edge_ids_per_tet_edge[tetrahedron_index, local_edge]
                        )
                        buckets.setdefault(eid, []).append(int(tetrahedron_index))
            else:  # vertex
                for tetrahedron_index in range(self.n_tetrahedra):
                    if not dry_mask[tetrahedron_index]:
                        continue
                    for atom_local in self.tetra_atoms[tetrahedron_index]:
                        buckets.setdefault(int(atom_local), []).append(
                            int(tetrahedron_index)
                        )
            # Star edges from the bucket's anchor: enough to make connected-components
            # see every member as connected (O(n) per bucket instead of O(n^2)).
            for tetras in buckets.values():
                unique = list(dict.fromkeys(tetras))
                if len(unique) < 2:
                    continue
                anchor = unique[0]
                for other in unique[1:]:
                    sources.append(anchor)
                    targets.append(other)

        adjacency = scientific_call(
            'scipy',
            coo_matrix,
            (
                np.ones(len(sources), dtype=np.int8),
                (np.asarray(sources, dtype=int), np.asarray(targets, dtype=int)),
            ),
            shape=(self.n_tetrahedra, self.n_tetrahedra),
        )
        _n_components, labels = scientific_call(
            'scipy', connected_components, adjacency, directed=False
        )

        nodes_by_label = {}
        for node in np.where(dry_mask)[0]:
            nodes_by_label.setdefault(int(labels[node]), []).append(int(node))

        edges_by_label = {}
        for edge in dry_edges:
            label = int(labels[edge['source_tetrahedron_id']])
            edges_by_label.setdefault(label, []).append(edge)

        dry_components = []
        for label, nodes in nodes_by_label.items():
            atom_indices = sorted(
                {
                    int(self.atom_indices_map[atom_index])
                    for node in nodes
                    for atom_index in self.tetra_atoms[node]
                }
            )
            component_edges = edges_by_label.get(label, [])
            tetrahedron_support = canonical_tetrahedron_support(
                [self.atom_indices_map[self.tetra_atoms[node]] for node in nodes]
            )
            dry_components.append(
                {
                    'id': int(label),
                    'graph_label': int(label),
                    'support_key': support_key(tetrahedron_support),
                    'tetrahedron_support': tetrahedron_support,
                    'tetrahedron_indices': nodes,
                    'atom_indices': atom_indices,
                    'size': len(nodes),
                    'include_in_compatibility_view': not min_size
                    or len(nodes) >= min_size,
                    'dry_edges': component_edges,
                    'dry_edge_face_ids': [edge['face_id'] for edge in component_edges],
                    'flags': [],
                }
            )
        return dry_components
