"""Strict dry contacts on the common subdivision used by the wet graph."""

from collections import deque
from fractions import Fraction
from typing import Any

from .probe_regions import cross, dot, sub


def _area_squared(polygon, scale):
    """Return exact squared polygon area in nm⁴ on the atlas lattice."""
    origin = polygon[0]
    vectors = [sub(p, origin) for p in polygon[1:]]
    normals = [cross(a, b) for a, b in zip(vectors, vectors[1:])]
    normal = tuple(map(sum, zip(*normals)))
    return Fraction(dot(normal, normal), 4 * scale**4)


def _pieces(network, cells, hull, overlaps):
    """Yield paired (cell, local face) incidences, or one incidence on the hull."""
    # A solid neighbor can lie beyond a flat row in the simplex table.
    # Match only solid incidences and use the validated tiling for the rest.
    pending: dict[tuple[int, ...], tuple[int, int]] = {}
    for cell in cells:
        if cell['rule'] == 'flat':
            continue
        i = cell['tetrahedron_id']
        for k, atoms in enumerate(network.face_atom_keys_per_tet_face[i]):
            face = tuple(map(int, atoms))
            opposite = pending.pop(face, None)
            if opposite is None:
                pending[face] = i, k
            else:
                yield opposite, (i, k), None
    for face in hull:
        yield pending.pop(face), None, None
    for a, b, polygon in overlaps:
        yield pending[a], pending[b], polygon


class _DryContacts:
    """Collect each positive-area D–D, D–W or D–hull piece once per query."""

    def __init__(self):
        self.edges: list[dict] = []
        self.interfaces: list[dict] = []

    def collect(self, network, atlas, cells, hull, overlaps):
        faces = network.face_ids_per_tet_face
        for left, right, polygon in _pieces(network, cells, hull, overlaps):
            if cells[left[0]]['region_ids']:
                if right is None or cells[right[0]]['region_ids']:
                    continue
                left, right = right, left
            internal = right is not None and not cells[right[0]]['region_ids']
            if internal and left > right:
                left, right = right, left
            i, k = left
            atoms = list(map(int, network.face_atom_keys_per_tet_face[left]))
            record: dict[str, Any] = {
                'face_id': int(faces[left]),
                'target_face_id': None if right is None else int(faces[right]),
                'face_atoms_local': atoms,
            }
            if polygon is None:
                # The source triangle already gives the complete geometry.
                polygon = tuple(atlas.xyz[v] for v in atoms)
            else:
                record['polygon_nm'] = [atlas.witnesses_nm(p) for p in polygon]
            record['area_squared_nm4'] = str(_area_squared(polygon, atlas.scale))
            if internal:
                self.edges.append(
                    dict(
                        record,
                        source_tetrahedron_id=i,
                        source_face_index=k,
                        target_tetrahedron_id=right[0],
                        target_face_index=right[1],
                    )
                )
            else:
                self.interfaces.append(
                    dict(
                        record,
                        dry_interface_id=len(self.interfaces) + 1,
                        tetrahedron_id=i,
                        face_index=k,
                        atom_indices=[int(network.atom_indices_map[v]) for v in atoms],
                        neighbor_tetrahedron_id=None if right is None else right[0],
                        target_face_index=None if right is None else right[1],
                        # These are candidates for body reach, never passage owners.
                        target_region_ids=[]
                        if right is None
                        else list(cells[right[0]]['region_ids']),
                        target_dry_component_id=None,
                        target_residence_state='ocean' if right is None else 'resident',
                        interface_kind='hull_blocked' if right is None else 'shore',
                        R_gate=float(network.face_r_gates_per_tet_face[left]),
                        permeability_state='non_permeable',
                        touches_hull=right is None,
                        touches_ocean=False,
                        flags=[],
                    )
                )


def _hop_depths(adjacency, roots):
    """Count dry links from the specified seed cells, leaving missing paths unset."""
    depths: dict[int, int | None] = dict.fromkeys(adjacency)
    queue: deque[tuple[int, int]] = deque()
    for i in roots:
        depths[i] = 0
        queue.append((i, 0))
    while queue:
        i, depth = queue.popleft()
        for j in adjacency[i]:
            if depths[j] is None:
                depths[j] = depth + 1
                queue.append((j, depth + 1))
    return depths
