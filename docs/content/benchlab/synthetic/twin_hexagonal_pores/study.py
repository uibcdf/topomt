"""Wall coverage, checked lumen paths and native DFND on the same 128 carbons."""

import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

import molsysmt as msm
import numpy as np
import pyunitwizard as puw

import topomt as tpm

PDB = tpm.systems['twin_hexagonal_pores']['twin_hexagonal_pores.pdb']
PROBE = 1.4  # Angstroms.
ORIGINAL = {'A': (1, 2, 3, 4), 'B': (1, 2, 3, 5), 'C': (1, 2, 5, 6), 'D': (1, 2, 4, 6)}


def spheres(unit: str = 'angstroms') -> tuple[np.ndarray, np.ndarray]:
    """Read the catalog coordinates and elemental vdW radii in the requested unit."""
    system = msm.convert(str(PDB), to_form='molsysmt.MolSys')
    xyz = msm.get(system, coordinates=True, structure_indices=0)
    radii = msm.physchem.get_atomic_radius(system, element='atom', definition='vdw')
    return puw.get_value(xyz, to_unit=unit)[0], puw.get_value(radii, to_unit=unit)


def wall_rings(xyz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Order the twelve wall columns around each pore in the x-z plane."""
    array = xyz[:96]
    columns = array[array[:, 1] == array[:, 1].min()][:, [0, 2]]

    def ordered(ring, center):
        angle = np.arctan2(ring[:, 1], ring[:, 0] - center)
        return ring[np.argsort(angle)]

    return ordered(columns[columns[:, 0] <= 0], xyz[2, 0]), ordered(
        columns[columns[:, 0] >= 0], xyz[4, 0]
    )


def wall_cover_bound(xyz: np.ndarray) -> float:
    """Bound the nearest wall-center distance over every lateral wall strip."""
    left, right = wall_rings(xyz)
    columns = set(map(tuple, left)) | set(map(tuple, right))
    # Four original atoms form the middle column of the common wall.
    wall_atoms = xyz[[0, 1, 6, 11, *range(16, 96)]]
    levels = np.unique(wall_atoms[:, 1])
    for level in levels:
        layer = wall_atoms[wall_atoms[:, 1] == level][:, [0, 2]]
        if set(map(tuple, layer)) != columns:
            raise ValueError('Incomplete axial wall layer')
    width = max(
        np.linalg.norm(ring - np.roll(ring, 1, axis=0), axis=1).max()
        for ring in (left, right)
    )
    return float(np.hypot(width, np.diff(levels).max()) / 2)


def reference() -> dict:
    """Certify all free regions and patches, and locate both ends of each lumen."""
    checkout = str(Path(__file__).resolve().parents[5])
    if checkout not in sys.path:
        sys.path.append(checkout)
    from devtools.reference_validator.model import (
        Atom,
        Model,
        Tetrahedron,
        point,
        scalar,
    )
    from devtools.reference_validator.power_cells import topology_certificate
    from devtools.reference_validator.verify.context import CheckedTopology
    from devtools.reference_validator.verify.geometry import segment_is_free

    received, radii = spheres('nm')
    xyz = [point(row.tolist()) for row in received]
    atoms = tuple(
        Atom(i, p, scalar(float(r))) for i, (p, r) in enumerate(zip(xyz, radii), 1)
    )
    radius = scalar(
        float(puw.get_value(puw.quantity(PROBE, 'angstroms'), to_unit='nm'))
    )
    model = Model(
        atoms,
        radius,
        Tetrahedron(tuple(xyz[:4])),
        sha256(PDB.read_bytes()).hexdigest(),
        interpretation='received_binary64_nm',
    ).with_center_hull()
    checked = CheckedTopology(model, topology_certificate(model))
    y_start, y_end = min(p[1] for p in xyz), max(p[1] for p in xyz)
    points = {}
    for side, x in [('left', xyz[2][0] / 2), ('right', xyz[4][0] / 2)]:
        points[side + '_start'] = point((x, y_start, 0))
        points[side + '_end'] = point((x, y_end, 0))
        points[side + '_far'] = point((3 * x, 0, 0))
    along = [('left_start', 'left_end'), ('right_start', 'right_end')]
    around = [('left_start', 'left_far'), ('right_start', 'right_far')]
    across = ('left_start', 'right_start')
    query = checked.query_anchors(anchors=points, pairs=[*along, *around, across])
    connected = [r['connected'] for r in query['pairs']]
    result = checked.result
    return {
        'regions': result['n_components'],
        'patches': result['n_boundary_patches'],
        'patches_per_region': [len(r['boundary_patch_ids']) for r in result['regions']],
        'end_patches': [
            query['locations'][name]['boundary_patch_id']
            for pair in along
            for name in pair
        ],
        'along': connected[:2],
        'around': connected[2:4],
        'across': connected[4],
        'straight': [segment_is_free(model, points[a], points[b]) for a, b in along],
    }


def native_result() -> dict:
    """Find the DFND components containing the left and right lumen anchors."""
    result = tpm.get_topography(
        str(PDB),
        method='dfnd',
        probe_radius=puw.quantity(PROBE, 'angstroms'),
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
        tuple(sorted(i + 1 for i in r['atom_indices'])): r['tetrahedron_id']
        for r in raw['tetrahedra']
    }
    groups = raw['wet_components']
    public = {
        f.source_id: type(f).__name__
        for f in result.features.values()
        if type(f).__name__ != 'Mouth'
    }
    lumens = {}
    for side, name in [('left', 'A'), ('right', 'C')]:
        # These tetrahedra contain the midpoints of the two straight paths.
        tet = cells[ORIGINAL[name]]
        group = next(g for g in groups if tet in g['tetrahedron_ids'])
        lumens[side] = {
            'group': group['id'],
            'native_family': group['family'],
            'public_class': public[group['component_key']],
            'exterior_links': group['n_external_links'],
        }
    boundary = raw['boundary_connectivity']
    return {
        'lumens': lumens,
        'same_component': lumens['left']['group'] == lumens['right']['group'],
        'surviving_cells': {name: ids in cells for name, ids in ORIGINAL.items()},
        'families': dict(Counter(g['family'] for g in groups)),
        'public_families': dict(Counter(public.values())),
        'patches': boundary.get('n_patches'),
        'boundary_status': boundary['status'],
    }
