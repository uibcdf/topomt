"""Geometry, exact reference and DFND queries for the six-carbon BenchLab case."""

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


PDB = tpm.systems['separated_gates']['separated_gates.pdb']
PROBES = (1.0, 1.4)
# Use PDB serials throughout the case. DFND's source indices begin at zero.
CELLS = {'A': (1, 2, 3, 4), 'B': (1, 2, 3, 5), 'C': (1, 2, 5, 6), 'D': (1, 2, 4, 6)}
GATES = {'AB': (1, 2, 3), 'BC': (1, 2, 5)}


def load_input(unit: str = 'angstroms') -> tuple['MolSys', np.ndarray, np.ndarray]:
    """Read the packaged PDB and the elemental vdW radii in the requested unit."""
    system = msm.convert(str(PDB), to_form='molsysmt.MolSys')
    xyz = msm.get(system, coordinates=True, structure_indices=0)
    radii = msm.physchem.get_atomic_radius(system, element='atom', definition='vdw')
    return (
        system,
        puw.get_value(xyz, to_unit=unit)[0],
        puw.get_value(radii, to_unit=unit),
    )


def gate_points(coordinates: np.ndarray) -> dict[str, np.ndarray]:
    """Locate interior points of the two triangular gates by barycentric weights."""
    return {
        name: (coordinates[i - 1] + coordinates[j - 1] + 2 * coordinates[k - 1]) / 4
        for name, (i, j, k) in GATES.items()
    }


def reference(probe: float) -> dict[str, dict]:
    """Verify the free components in each tetrahedron and the whole center hull."""
    # Jupyter starts in the case directory. The checker lives in the source checkout.
    checkout = str(Path(__file__).resolve().parents[5])
    if checkout not in sys.path:
        sys.path.append(checkout)
    from devtools.reference_validator.model import Atom, Model, Tetrahedron
    from devtools.reference_validator.power_cells import topology_certificate
    from devtools.reference_validator.verify.context import CheckedTopology

    _, xyz, radii = load_input('nm')
    coords = np.array([[Fraction(float(v)) for v in p] for p in xyz], dtype=object)
    atoms = tuple(
        Atom(i, tuple(p), float(r)) for i, (p, r) in enumerate(zip(coords, radii), 1)
    )
    probe_nm = puw.get_value(puw.quantity(probe, 'angstroms'), to_unit='nm')
    source = sha256(PDB.read_bytes()).hexdigest()
    anchors = {name: tuple(p) for name, p in gate_points(coords).items()}
    models = {
        name: Model(
            atoms,
            float(probe_nm),
            Tetrahedron(tuple(tuple(coords[i - 1]) for i in ids)),
            source,
            interpretation='received_binary64_nm',
        )
        for name, ids in CELLS.items()
    }
    models['hull'] = models['B'].with_center_hull()
    result = {}
    for name, model in models.items():
        checked = CheckedTopology(model, topology_certificate(model))
        row = {
            'regions': checked.result['n_components'],
            'boundary_patches': checked.result['n_boundary_patches'],
        }
        if name in ('B', 'hull'):
            answer = checked.query_anchors(anchors=anchors, pairs=[('AB', 'BC')])
            row['gate_regions'] = {
                g: v['region_id'] for g, v in answer['locations'].items()
            }
            row['gates_connected'] = answer['pairs'][0]['connected']
        result[name] = row
    return result


def native_result(probe: float) -> dict:
    """Read local capacities, graph connectivity and features from public Topography."""
    result = tpm.get_topography(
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
    raw = result.dfnd.raw
    cells = {
        tuple(sorted(i + 1 for i in row['atom_indices'])): row
        for row in raw['tetrahedra']
    }
    faces = {
        name: [
            row
            for row in raw['faces']
            if tuple(sorted(i + 1 for i in row['atom_indices'])) == ids
        ]
        for name, ids in GATES.items()
    }
    for name, rows in faces.items():
        left, right = (cells[CELLS[n]]['tetrahedron_id'] for n in name)
        incidence = {
            (r['owner_tetrahedron_id'], r['neighbor_tetrahedron_id']) for r in rows
        }
        if incidence != {(left, right), (right, left)}:
            raise ValueError(f'The Delaunay cells incident on {name} changed')
    boundary = raw['boundary_connectivity']
    return {
        'residence_A': {n: 10 * cells[ids]['R_residence'] for n, ids in CELLS.items()},
        'resident': {
            n: cells[ids]['residence_state'] == 'resident' for n, ids in CELLS.items()
        },
        'gate_A': {n: 10 * min(r['R_gate'] for r in rows) for n, rows in faces.items()},
        'permeable': {
            n: all(r['permeability_state'] == 'permeable' for r in rows)
            for n, rows in faces.items()
        },
        'families': [r['family'] for r in raw['wet_components']],
        'boundary_status': boundary['status'],
        'hull_patches': boundary['n_patches'],
        'public_features': [type(v).__name__ for v in result.features.values()],
    }
