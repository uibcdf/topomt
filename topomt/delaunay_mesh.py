"""Delaunay-based geometric substrate for TopoMT."""

from typing import Self

import numpy as np
from scipy.spatial import Delaunay

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed, scientific_call
from topomt.tools.geometry.arrays import _GeometrySnapshot

_SIMPLEX_FACE_LOCAL_INDICES = (
    (1, 2, 3),  # face opposite vertex 0 → matches neighbors[s, 0]
    (0, 2, 3),  # face opposite vertex 1 → matches neighbors[s, 1]
    (0, 1, 3),  # face opposite vertex 2 → matches neighbors[s, 2]
    (0, 1, 2),  # face opposite vertex 3 → matches neighbors[s, 3]
)


_DIAGNOSTIC_BATCH_SIZE = 256


def _simplex_blocks(indices, points):
    for start in range(0, len(indices), _DIAGNOSTIC_BATCH_SIZE):
        block = slice(start, start + _DIAGNOSTIC_BATCH_SIZE)
        yield block, points[indices[block]]


def _squared_norm(vectors):
    # Keep the scalar dot's contraction order for three-component vectors.
    return (vectors[..., None, :] @ vectors[..., :, None])[..., 0, 0]


def _tetrahedron_volumes(points_of_alpha_sphere, points):
    volumes = np.empty(len(points_of_alpha_sphere), dtype=float)
    for block, tetrahedra in _simplex_blocks(points_of_alpha_sphere, points):
        matrices = np.ones((len(tetrahedra), 4, 4), dtype=float)
        matrices[..., :3] = tetrahedra
        volumes[block] = np.abs(np.linalg.det(matrices) / 6.0)
    return volumes


def _tetrahedron_edge_extrema(points_of_alpha_sphere, points):
    min_edges = np.empty(len(points_of_alpha_sphere), dtype=float)
    max_edges = np.empty_like(min_edges)
    sources, targets = (0, 0, 0, 1, 1, 2), (1, 2, 3, 2, 3, 3)
    for block, tetrahedra in _simplex_blocks(points_of_alpha_sphere, points):
        vectors = tetrahedra[:, sources] - tetrahedra[:, targets]
        lengths = np.sqrt(_squared_norm(vectors))
        min_edges[block] = lengths.min(axis=1)
        max_edges[block] = lengths.max(axis=1)
    return min_edges, max_edges


def _tetrahedron_condition_numbers(points_of_alpha_sphere, points):
    condition_numbers = np.empty(len(points_of_alpha_sphere), dtype=float)
    for block, tetrahedra in _simplex_blocks(points_of_alpha_sphere, points):
        matrices = 2.0 * (tetrahedra[:, 1:] - tetrahedra[:, :1])
        condition_numbers[block] = np.linalg.cond(matrices)
    return condition_numbers


def _circumsphere_centers_radii(points_of_alpha_sphere, points):
    centers = np.empty((len(points_of_alpha_sphere), 3), dtype=float)
    radii = np.zeros(len(points_of_alpha_sphere), dtype=float)

    for block, tetrahedra in _simplex_blocks(points_of_alpha_sphere, points):
        origins = tetrahedra[:, 0]
        displacements = tetrahedra[:, 1:] - tetrahedra[:, :1]
        matrices = 2.0 * displacements
        vectors = _squared_norm(displacements)
        try:
            relative = np.linalg.solve(matrices, vectors[..., None])[..., 0]
        except np.linalg.LinAlgError:
            # A singular row makes the batched solve fail. Retry only this
            # block and keep the centroid and zero radius for singular cells.
            for index, (matrix, vector) in enumerate(
                zip(matrices, vectors, strict=True)
            ):
                row = block.start + index
                try:
                    relative_center = np.linalg.solve(matrix, vector)
                except np.linalg.LinAlgError:
                    centers[row] = tetrahedra[index].mean(axis=0)
                else:
                    centers[row] = relative_center + origins[index]
                    radii[row] = np.linalg.norm(relative_center)
        else:
            centers[block] = relative + origins
            radii[block] = np.sqrt(_squared_norm(relative))

    return centers, radii


def _tetrahedron_near_cospherical_counts(
    points_of_alpha_sphere, points, centers, radii, tolerance
):
    near_cospherical_counts = np.zeros(len(points_of_alpha_sphere), dtype=int)

    for index, tetrahedron_indices in enumerate(points_of_alpha_sphere):
        tetrahedron_index_set = set(int(ii) for ii in tetrahedron_indices)
        center = centers[index]
        radius = radii[index]

        for point_index, point in enumerate(points):
            if point_index in tetrahedron_index_set:
                continue
            delta = abs(np.linalg.norm(point - center) - radius)
            if delta <= tolerance:
                near_cospherical_counts[index] += 1

    return near_cospherical_counts


class DelaunayMesh(_GeometrySnapshot):
    """Persistent Delaunay mesh with alpha-sphere-derived views.

    Parameters
    ----------
    points : array-like or quantity, shape (n, 3)
        Point coordinates used to build the Delaunay triangulation.
    atom_radii : array-like or quantity, optional
        Atomic radii aligned with ``points``. When provided, they are stored as
        magnitudes in nanometers.

    Notes
    -----
    The mesh is the primary geometric representation. Alpha-sphere data is
    exposed as a derived view through circumcenter- and circumradius-based
    arrays associated with the Delaunay simplices.
    """

    @attributed('geometry', route='native')
    def __init__(self, points=None, atom_radii=None, *, _triangulation=None):

        self.points = None
        self.n_points = 0
        self.atom_radii = None

        self.simplices = None
        self.oriented_simplices = None
        self.neighbors = None

        self.alpha_sphere_centers = None
        self.alpha_sphere_radii = None
        self.alpha_sphere_atom_indices = None
        self.n_alpha_spheres = 0
        self.alpha_sphere_volumes = None

        self._alpha_sphere_neighbor_map = None
        self._alpha_sphere_neighbor_pairs = None
        self._min_edges = None
        self._max_edges = None
        self._condition_numbers = None
        self._simplex_faces = None
        self._boundary_face_records = None
        self._face_index_by_atoms = None
        self._face_index_by_owner = None

        if points is None:
            return

        if puw.is_quantity(points):
            points_value = np.asarray(puw.get_value(points, to_unit='nm'), dtype=float)
        else:
            points_value = np.asarray(points, dtype=float)

        if points_value.ndim != 2 or points_value.shape[1] != 3:
            raise ValueError('points must have shape (n, 3)')

        self.points = points_value
        self.n_points = points_value.shape[0]

        if atom_radii is not None:
            if puw.is_quantity(atom_radii):
                atom_radii_value = np.asarray(
                    puw.get_value(atom_radii, to_unit='nm'),
                    dtype=float,
                )
            else:
                atom_radii_value = np.asarray(atom_radii, dtype=float)

            if atom_radii_value.ndim != 1 or atom_radii_value.shape[0] != self.n_points:
                raise ValueError('atom_radii must have shape (n_points,)')

            self.atom_radii = atom_radii_value

        triangulation = _triangulation
        if triangulation is None:
            triangulation = scientific_call('qhull', Delaunay, points_value)

        self.oriented_simplices = np.asarray(triangulation.simplices, dtype=int)
        self.simplices = np.sort(self.oriented_simplices.copy(), axis=1)
        self.neighbors = np.asarray(triangulation.neighbors, dtype=int)

        self.alpha_sphere_atom_indices = self.simplices.copy()
        self.alpha_sphere_centers, self.alpha_sphere_radii = (
            _circumsphere_centers_radii(
                self.alpha_sphere_atom_indices,
                points_value,
            )
        )
        self.n_alpha_spheres = self.alpha_sphere_centers.shape[0]
        self.alpha_sphere_volumes = _tetrahedron_volumes(
            self.alpha_sphere_atom_indices, points_value
        )
        self._min_edges, self._max_edges = _tetrahedron_edge_extrema(
            self.alpha_sphere_atom_indices,
            points_value,
        )
        self._condition_numbers = _tetrahedron_condition_numbers(
            self.alpha_sphere_atom_indices,
            points_value,
        )

        self._alpha_sphere_neighbor_map = {
            int(index): sorted(
                int(neighbor) for neighbor in simplex_neighbors if neighbor != -1
            )
            for index, simplex_neighbors in enumerate(self.neighbors)
        }

        pairs = []
        for source, source_neighbors in self._alpha_sphere_neighbor_map.items():
            for target in source_neighbors:
                if source < target:
                    pairs.append((source, target))
        self._alpha_sphere_neighbor_pairs = np.asarray(pairs, dtype=int)

    def freeze(self) -> Self:
        """Protect the current geometry and return this mesh.

        Returns
        -------
        DelaunayMesh
            This mesh, with owned read-only array storage. Repeated calls reuse
            immutable buffers. Public attribute replacement and destructive
            mesh operations are rejected; lazy derived lookups remain available.

        Notes
        -----
        Meshes remain mutable until this method is called. Frozen arrays expose
        inexpensive views; independently editable arrays require an explicit
        ``.copy()``. Deep copies safely share immutable numeric storage while
        copying mutable metadata. Changed input requires a new mesh.

        Examples
        --------
        >>> mesh = DelaunayMesh(np.array([[0., 0., 0.], [1., 0., 0.],
        ...                              [0., 1., 0.], [0., 0., 1.]]))
        >>> mesh.freeze() is mesh
        True
        >>> mesh.points.flags.writeable
        False
        """
        self._freeze_arrays()
        return self

    @property
    def n_simplices(self):
        """Return the number of simplices currently exposed by the mesh."""

        return self.n_alpha_spheres

    @property
    def simplex_centers(self):
        """Return simplex-associated circumcenters."""

        return self.alpha_sphere_centers

    @property
    def simplex_radii(self):
        """Return simplex-associated circumradii."""

        return self.alpha_sphere_radii

    @property
    def simplex_atom_indices(self):
        """Return simplex-to-atom membership."""

        return self.alpha_sphere_atom_indices

    @property
    def simplex_volumes(self):
        """Return simplex volumes."""

        return self.alpha_sphere_volumes

    def get_alpha_sphere_neighbors(self) -> dict[int, list[int]]:
        """Return alpha-sphere adjacency induced by simplex face sharing."""

        if vars(self).get('_geometry_frozen', False):
            return {
                node: neighbors.copy()
                for node, neighbors in self._alpha_sphere_neighbor_map.items()
            }
        return self._alpha_sphere_neighbor_map

    def get_alpha_sphere_neighbor_pairs(self) -> np.ndarray:
        """Return alpha-sphere adjacency as unique index pairs."""

        return self._alpha_sphere_neighbor_pairs.copy()

    def get_simplex_neighbors(self) -> dict[int, list[int]]:
        """Return simplex adjacency induced by shared faces."""

        return self.get_alpha_sphere_neighbors()

    def get_simplex_neighbor_pairs(self) -> np.ndarray:
        """Return simplex adjacency as unique index pairs."""

        return self.get_alpha_sphere_neighbor_pairs()

    def get_simplex_faces(self) -> np.ndarray:
        """Return the sorted atom triples for each simplex face."""

        if self._simplex_faces is None:
            simplex_faces = np.empty((self.simplices.shape[0], 4, 3), dtype=int)
            for face_index, local_indices in enumerate(_SIMPLEX_FACE_LOCAL_INDICES):
                simplex_faces[:, face_index, :] = np.sort(
                    self.oriented_simplices[:, local_indices],
                    axis=1,
                )
            self._simplex_faces = simplex_faces
        return self._simplex_faces.copy()

    def _ensure_face_index_cache(self) -> None:
        """Build global triangle indices from unique face atom triples."""

        if (
            self._face_index_by_atoms is not None
            and self._face_index_by_owner is not None
        ):
            return

        face_index_by_atoms = {}
        face_index_by_owner = {}

        next_face_index = 1
        for simplex_index in range(self.simplices.shape[0]):
            for face_index in range(4):
                face_atoms = self.get_face_atoms(simplex_index, face_index)
                global_face_index = face_index_by_atoms.get(face_atoms)
                if global_face_index is None:
                    global_face_index = next_face_index
                    face_index_by_atoms[face_atoms] = global_face_index
                    next_face_index += 1
                face_index_by_owner[(int(simplex_index), int(face_index))] = int(
                    global_face_index
                )

        self._face_index_by_atoms = face_index_by_atoms
        self._face_index_by_owner = face_index_by_owner

    def get_face_atoms(
        self, simplex_index: int, face_index: int
    ) -> tuple[int, int, int]:
        """Return the atom indices of a simplex face as a sorted triple."""

        local_indices = _SIMPLEX_FACE_LOCAL_INDICES[int(face_index)]
        return tuple(
            sorted(
                int(atom_index)
                for atom_index in self.oriented_simplices[
                    int(simplex_index), local_indices
                ]
            )
        )

    def get_face_index(self, simplex_index: int, face_index: int) -> int:
        """Return the global triangle index analogous to historical `TrIndex`."""

        self._ensure_face_index_cache()
        return int(self._face_index_by_owner[(int(simplex_index), int(face_index))])

    def get_face_index_from_atoms(self, face_atoms: tuple[int, int, int]) -> int | None:
        """Return the global triangle index for a sorted face triple if present."""

        self._ensure_face_index_cache()
        return self._face_index_by_atoms.get(
            tuple(sorted(int(atom_index) for atom_index in face_atoms))
        )

    def get_face_owner_indices(
        self, simplex_index: int, face_index: int
    ) -> tuple[int, int]:
        """Return the two tetrahedron owners of one face.

        The first owner is always the supplied local owner. The second owner is
        the neighboring tetrahedron index, or ``-1`` for hull faces.
        """

        simplex_index = int(simplex_index)
        face_index = int(face_index)
        return (simplex_index, int(self.neighbors[simplex_index, face_index]))

    def get_boundary_face_records(self) -> list[tuple[int, int, tuple[int, int, int]]]:
        """Return boundary faces as ``(simplex_index, face_index, face_atoms)`` records."""

        if self._boundary_face_records is None:
            records = []
            for simplex_index, simplex_neighbors in enumerate(self.neighbors):
                for face_index, neighbor in enumerate(simplex_neighbors):
                    if neighbor == -1:
                        records.append(
                            (
                                int(simplex_index),
                                int(face_index),
                                self.get_face_atoms(simplex_index, face_index),
                            )
                        )
            self._boundary_face_records = records
        return list(self._boundary_face_records)

    def filter_alpha_spheres(
        self,
        min_radius=None,
        max_radius=None,
    ) -> np.ndarray:
        """Return a boolean mask selecting alpha-spheres by radius."""

        if self.alpha_sphere_radii is None:
            return np.zeros(0, dtype=bool)

        mask = np.ones(self.n_alpha_spheres, dtype=bool)

        if min_radius is not None:
            if puw.is_quantity(min_radius):
                min_radius_value = float(puw.get_value(min_radius, to_unit='nm'))
            else:
                min_radius_value = float(min_radius)
            mask &= self.alpha_sphere_radii >= min_radius_value

        if max_radius is not None:
            if puw.is_quantity(max_radius):
                max_radius_value = float(puw.get_value(max_radius, to_unit='nm'))
            else:
                max_radius_value = float(max_radius)
            mask &= self.alpha_sphere_radii <= max_radius_value

        return mask

    @property
    def centers(self):
        return self.alpha_sphere_centers

    @property
    def radii(self):
        return self.alpha_sphere_radii

    @property
    def points_of_alpha_sphere(self):
        return self.alpha_sphere_atom_indices

    def get_neighbors(self, criterion='face'):
        """Return alpha-sphere adjacency induced by simplex face sharing."""

        return self.get_alpha_sphere_neighbors()

    def get_volumes(self):
        """Return alpha-sphere-associated tetrahedron volumes."""

        return self.alpha_sphere_volumes

    def _rebuild_neighbor_cache(self, simplices, neighbors):
        self.simplices = simplices
        self.neighbors = neighbors
        self.alpha_sphere_atom_indices = simplices
        self.n_alpha_spheres = simplices.shape[0]
        self._simplex_faces = None
        self._boundary_face_records = None
        self._face_index_by_atoms = None
        self._face_index_by_owner = None
        self._alpha_sphere_neighbor_map = {
            int(index): sorted(
                int(neighbor) for neighbor in simplex_neighbors if neighbor != -1
            )
            for index, simplex_neighbors in enumerate(neighbors)
        }
        pairs = []
        for source, source_neighbors in self._alpha_sphere_neighbor_map.items():
            for target in source_neighbors:
                if source < target:
                    pairs.append((source, target))
        self._alpha_sphere_neighbor_pairs = np.asarray(pairs, dtype=int)

    def remove_alpha_spheres(self, indices):
        """Remove selected alpha-sphere-derived entries from the mesh view."""

        if self.n_alpha_spheres == 0:
            return

        mask = np.ones(self.n_alpha_spheres, dtype=bool)
        mask[np.asarray(indices, dtype=int)] = False

        old_to_new = {
            int(old_index): int(new_index)
            for new_index, old_index in enumerate(np.where(mask)[0])
        }

        self._alpha_sphere_neighbor_map = {
            old_to_new[old_index]: [
                old_to_new[neighbor] for neighbor in neighbors if neighbor in old_to_new
            ]
            for old_index, neighbors in self._alpha_sphere_neighbor_map.items()
            if old_index in old_to_new
        }

        pairs = []
        for source, source_neighbors in self._alpha_sphere_neighbor_map.items():
            for target in source_neighbors:
                if source < target:
                    pairs.append((source, target))
        self._alpha_sphere_neighbor_pairs = np.asarray(pairs, dtype=int)
        self._simplex_faces = None
        self._boundary_face_records = None
        self._face_index_by_atoms = None
        self._face_index_by_owner = None

        self.alpha_sphere_centers = self.alpha_sphere_centers[mask]
        self.alpha_sphere_radii = self.alpha_sphere_radii[mask]
        self.alpha_sphere_atom_indices = self.alpha_sphere_atom_indices[mask]
        self.alpha_sphere_volumes = self.alpha_sphere_volumes[mask]
        self.simplices = self.simplices[mask]
        self.oriented_simplices = self.oriented_simplices[mask]
        self._min_edges = self._min_edges[mask]
        self._max_edges = self._max_edges[mask]
        self._condition_numbers = self._condition_numbers[mask]
        self.n_alpha_spheres = int(np.count_nonzero(mask))

        if self.n_alpha_spheres == 0:
            self.alpha_sphere_centers = np.zeros((0, 3), dtype=float)
            self.alpha_sphere_radii = np.zeros(0, dtype=float)
            self.alpha_sphere_atom_indices = np.zeros((0, 4), dtype=int)
            self.alpha_sphere_volumes = np.zeros(0, dtype=float)
            self.simplices = np.zeros((0, 4), dtype=int)
            self.oriented_simplices = np.zeros((0, 4), dtype=int)
            self._min_edges = np.zeros(0, dtype=float)
            self._max_edges = np.zeros(0, dtype=float)
            self._condition_numbers = np.zeros(0, dtype=float)
            self._alpha_sphere_neighbor_map = {}
            self._alpha_sphere_neighbor_pairs = np.zeros((0, 2), dtype=int)

    def keep_alpha_spheres(self, mask):
        """Keep only the alpha-sphere-derived entries selected by a boolean mask."""

        boolean_mask = np.asarray(mask, dtype=bool)
        if boolean_mask.shape != (self.n_alpha_spheres,):
            raise ValueError('mask must have shape (n_alpha_spheres,)')
        if np.all(boolean_mask):
            return
        self.remove_alpha_spheres(np.where(~boolean_mask)[0])

    def remove_small_alpha_spheres(self, minimum_radius):
        """Remove alpha-sphere entries below a radius threshold."""

        if puw.is_quantity(minimum_radius):
            minimum_radius_value = float(puw.get_value(minimum_radius, to_unit='nm'))
        else:
            minimum_radius_value = float(minimum_radius)
        self.keep_alpha_spheres(self.alpha_sphere_radii >= minimum_radius_value)

    def remove_big_alpha_spheres(self, maximum_radius):
        """Remove alpha-sphere entries above a radius threshold."""

        if puw.is_quantity(maximum_radius):
            maximum_radius_value = float(puw.get_value(maximum_radius, to_unit='nm'))
        else:
            maximum_radius_value = float(maximum_radius)
        self.keep_alpha_spheres(self.alpha_sphere_radii <= maximum_radius_value)

    def get_points_of_alpha_spheres(self, indices):
        """Return unique point indices touching a set of alpha-sphere entries."""

        return np.unique(
            self.alpha_sphere_atom_indices[np.asarray(indices, dtype=int)].reshape(-1)
        )

    def get_ambiguity_indicators(self, cospherical_tolerance=0.01):
        """Return geometric indicators of potentially ambiguous alpha-sphere entries."""

        if puw.is_quantity(cospherical_tolerance):
            tolerance = float(puw.get_value(cospherical_tolerance, to_unit='nm'))
        else:
            tolerance = float(cospherical_tolerance)

        normalized_volumes = np.divide(
            self.alpha_sphere_volumes,
            np.power(self._min_edges, 3),
            out=np.zeros_like(self.alpha_sphere_volumes),
            where=self._min_edges > 0.0,
        )
        radius_over_min_edge = np.divide(
            self.alpha_sphere_radii,
            self._min_edges,
            out=np.zeros_like(self.alpha_sphere_radii),
            where=self._min_edges > 0.0,
        )
        near_cospherical_counts = _tetrahedron_near_cospherical_counts(
            self.alpha_sphere_atom_indices,
            self.points,
            self.alpha_sphere_centers,
            self.alpha_sphere_radii,
            tolerance,
        )

        return {
            'volume': self.alpha_sphere_volumes.copy(),
            'normalized_volume': normalized_volumes,
            'min_edge': self._min_edges.copy(),
            'max_edge': self._max_edges.copy(),
            'radius_over_min_edge': radius_over_min_edge,
            'condition_number': self._condition_numbers.copy(),
            'near_cospherical_count': near_cospherical_counts,
        }

    def get_potentially_ambiguous_alpha_spheres(
        self,
        cospherical_tolerance=0.01,
        minimum_near_cospherical_count=1,
        minimum_condition_number=10.0,
        maximum_normalized_volume=None,
    ):
        """Return indices of alpha-sphere entries that look geometrically ambiguous."""

        indicators = self.get_ambiguity_indicators(
            cospherical_tolerance=cospherical_tolerance
        )
        mask = np.zeros(self.n_alpha_spheres, dtype=bool)

        if minimum_near_cospherical_count is not None:
            mask |= indicators['near_cospherical_count'] >= int(
                minimum_near_cospherical_count
            )

        if minimum_condition_number is not None:
            mask |= indicators['condition_number'] >= float(minimum_condition_number)

        if maximum_normalized_volume is not None:
            mask |= indicators['normalized_volume'] <= float(maximum_normalized_volume)

        return np.where(mask)[0], indicators
