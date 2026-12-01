"""Shared input and regular-tetrahedron geometry for the BenchLab notebooks."""

from itertools import combinations
from pathlib import Path
from typing import TYPE_CHECKING

import molsysmt as msm
import numpy as np
import pyunitwizard as puw

if TYPE_CHECKING:
    from molsysmt.native.molsys import MolSys

    from topomt import Topography


PDB_PATH = (
    Path(__file__).resolve().parent / 'artifacts/regular_tetrahedron_v1/input_atom.pdb'
)
PROBES = (1.2, 1.4, 1.7)
RADIUS = 1.7
EPSILON = 1e-6
CLEARANCE_ATOL = 1e-6
HULL_RTOL = 1e-12


def load_input() -> tuple['MolSys', np.ndarray, np.ndarray]:
    """Load the comparison PDB and assign the native carbon radii, in Å."""
    system = msm.convert(str(PDB_PATH), to_form='molsysmt.MolSys')
    coordinates = msm.get(system, coordinates=True, structure_indices=0)
    radii = msm.physchem.get_atomic_radius(system, element='atom', definition='vdw')
    coords = np.asarray(puw.get_value(coordinates, to_unit='angstroms'))[0]
    radii = np.asarray(puw.get_value(radii, to_unit='angstroms'))
    np.testing.assert_allclose(radii, [RADIUS] * 4, rtol=0, atol=1e-14)
    return system, coords, radii


def reference_geometry(
    coordinates: np.ndarray, radius: float
) -> tuple[float, float, float, float]:
    """Return the edge, face and residence clearances, and hull volume in Å units."""
    if coordinates.shape != (4, 3):
        raise ValueError('Expected four atomic centers')
    distances = np.array(
        [
            np.linalg.norm(coordinates[i] - coordinates[j])
            for i, j in combinations(range(4), 2)
        ]
    )
    edge = float(distances.mean())
    if edge <= 0 or not np.allclose(distances, edge, rtol=HULL_RTOL, atol=0):
        raise ValueError('The input must be a regular tetrahedron')
    face = edge / np.sqrt(3) - radius
    residence = edge * np.sqrt(6) / 4 - radius
    hull = edge**3 / (6 * np.sqrt(2))
    return edge, float(face), float(residence), float(hull)


def receive_public(system: 'MolSys', probe: float, min_size: int = 0) -> 'Topography':
    """Compute public Topography on the loaded PDB with the study query."""
    from topomt import get_topography

    return get_topography(
        system,
        method='dfnd',
        probe_radius=puw.quantity(probe, 'angstroms'),
        epsilon=puw.quantity(EPSILON, 'angstroms'),
        min_size=min_size,
        transit_policy='with_connectors',
        gate_intrusion_policy='flag_only',
        dry_adjacency='face',
        residence_tolerance=puw.quantity(0.0, 'angstroms'),
        permeability_tolerance=puw.quantity(0.0, 'angstroms'),
    )
