"""Read the repeated PDB and check the two passages in its finite center hull."""

import sys
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from typing import TYPE_CHECKING

import molsysmt as msm
import numpy as np
import pyunitwizard as puw

import topomt as tpm

if TYPE_CHECKING:
    from molsysmt.native.molsys import MolSys

PDB = tpm.systems['parallel_passages']['parallel_passages.pdb']
# Vertex order: the central pair, the left site, then the right site.
CELLS = {
    'B-': (7, 1, 8, 10),
    'D-': (7, 1, 9, 11),
    'B': (1, 2, 3, 5),
    'D': (1, 2, 4, 6),
    'B+': (2, 12, 13, 15),
    'D+': (2, 12, 14, 16),
}


def load_input(unit: str = 'angstroms') -> tuple['MolSys', np.ndarray, np.ndarray]:
    """Read the catalog PDB with elemental carbon radii in the requested unit."""
    system = msm.convert(str(PDB), to_form='molsysmt.MolSys')
    xyz = msm.get(system, coordinates=True, structure_indices=0)
    radii = msm.physchem.get_atomic_radius(system, element='atom', definition='vdw')
    return (
        system,
        puw.get_value(xyz, to_unit=unit)[0],
        puw.get_value(radii, to_unit=unit),
    )


def paths(xyz: np.ndarray) -> dict[str, dict[str, tuple]]:
    """Place each end on a hull face and each intermediate point inside a named cell."""

    def blend(serials, weights):
        points = xyz[np.array(serials) - 1]
        return tuple(sum(w * point for w, point in zip(weights, points)) / sum(weights))

    routes = {}
    for side, entry, exit_, lateral in (
        ('left', (7, 8, 9), (12, 13, 14), (10, 2)),
        ('right', (7, 10, 11), (12, 15, 16), (2, 10)),
    ):
        route = {'start': blend(entry, (2, 1, 1))}
        for cell, serials in CELLS.items():
            central = (3, 1) if cell.startswith('B') else (1, 3)
            route[cell] = blend(serials, (*central, *lateral))
        route['end'] = blend(exit_, (2, 1, 1))
        routes[side] = route
    return routes


def reference(probe: float) -> dict:
    """Check continuous longitudinal paths and transverse connectivity with all atoms."""
    # The independent checker lives in the checkout above the notebook directory.
    checkout = str(Path(__file__).resolve().parents[5])
    if checkout not in sys.path:
        sys.path.append(checkout)
    from devtools.reference_validator.model import Atom, Model, Tetrahedron
    from devtools.reference_validator.power_cells import topology_certificate
    from devtools.reference_validator.verify.context import CheckedTopology
    from devtools.reference_validator.verify.geometry import segment_is_free

    _, received, radii = load_input('nm')
    xyz = np.array([[Fraction(float(v)) for v in p] for p in received], dtype=object)
    atoms = tuple(
        Atom(i, tuple(p), float(r)) for i, (p, r) in enumerate(zip(xyz, radii), 1)
    )
    radius = float(puw.get_value(puw.quantity(probe, 'angstroms'), to_unit='nm'))
    digest = sha256(PDB.read_bytes()).hexdigest()
    routes = paths(xyz)
    models = {
        cell: Model(
            atoms,
            radius,
            Tetrahedron(tuple(tuple(xyz[i - 1]) for i in serials)),
            digest,
            interpretation='received_binary64_nm',
        )
        for cell, serials in CELLS.items()
    }
    hull = models['B'].with_center_hull()
    checked = CheckedTopology(hull, topology_certificate(hull))
    ends = {
        f'{side}_{end}': route[end]
        for side, route in routes.items()
        for end in ('start', 'end')
    }
    pairs = [
        ('left_start', 'left_end'),
        ('right_start', 'right_end'),
        ('left_start', 'right_start'),
    ]
    result = checked.query_anchors(anchors=ends, pairs=pairs)
    along_left, along_right, across = (pair['connected'] for pair in result['pairs'])
    free_segments = {}
    for side, route in routes.items():
        points = list(route.values())
        free_segments[side] = all(
            segment_is_free(hull, a, b) for a, b in zip(points, points[1:])
        )
    cell_regions, cell_crossings = {}, {}
    for cell, model in models.items():
        local = CheckedTopology(model, topology_certificate(model))
        witnesses = {side: route[cell] for side, route in routes.items()}
        query = local.query_anchors(anchors=witnesses, pairs=[('left', 'right')])
        if any(
            location['point_state'] != 'free'
            for location in query['locations'].values()
        ):
            raise ValueError(f'A path waypoint is outside the free space in {cell}')
        cell_regions[cell] = local.result['n_components']
        cell_crossings[cell] = query['pairs'][0]['connected']
    topology = checked.result
    return {
        'regions': topology['n_components'],
        'patches_per_region': [
            len(r['boundary_patch_ids']) for r in topology['regions']
        ],
        'end_patches': [
            result['locations'][name]['boundary_patch_id'] for name in ends
        ],
        'along': {'left': along_left, 'right': along_right},
        'across': across,
        'free_segments': free_segments,
        'cell_regions': cell_regions,
        'cell_crossings': cell_crossings,
    }


def native_result(probe: float) -> dict:
    """Inspect the finite graph, shared faces, public features and hull patches."""
    topo = tpm.get_topography(
        str(PDB),
        method='dfnd',
        probe_radius=puw.quantity(probe, 'angstroms'),
        epsilon='0.000001 angstroms',
        min_size=0,
        transit_policy='with_connectors',
        gate_intrusion_policy='flag_only',
        dry_adjacency='face',
        residence_tolerance='0 angstroms',
        permeability_tolerance='0 angstroms',
    )
    raw = topo.dfnd.raw
    serials = {
        r['tetrahedron_id']: tuple(sorted(i + 1 for i in r['atom_indices']))
        for r in raw['tetrahedra']
    }
    names = {tuple(sorted(ids)): name for name, ids in CELLS.items()}
    states = {
        names[serials[r['tetrahedron_id']]]: r['combined_class']
        for r in raw['tetrahedra']
        if serials[r['tetrahedron_id']] in names
    }
    central = {CELLS['B'], CELLS['D']}
    outside_faces = {(1, 3, 5), (2, 3, 5), (1, 4, 6), (2, 4, 6)}
    neighbors, transit = {}, set()
    for face in raw['faces']:
        owner = serials[face['owner_tetrahedron_id']]
        neighbor = serials.get(face['neighbor_tetrahedron_id'])
        vertices = tuple(sorted(i + 1 for i in face['atom_indices']))
        if owner in central and vertices in outside_faces:
            neighbors[vertices] = neighbor
        if neighbor is not None and face['transit_edge']:
            transit.add((owner, neighbor))
    a, b, c = (1, 2, 3, 4), CELLS['B'], (1, 2, 5, 6)
    boundary = raw['boundary_connectivity']
    return {
        'wet_groups': len(raw['wet_components']),
        'graph_A_B_C': (a, b) in transit and (b, c) in transit,
        'boundary_status': boundary['status'],
        'hull_patches': boundary.get('n_patches'),
        'features': [type(f).__name__ for f in topo.features.values()],
        'named_cells': states,
        'outer_neighbors': neighbors,
        'flat_cells': [
            serials[r['tetrahedron_id']]
            for r in raw['tetrahedra']
            if r['volume_topological'] == 0
        ],
    }
