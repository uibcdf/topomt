"""Map full-graph hydrophobic matches onto a synthetic four-carbon wall."""

import molsysmt as msm
from rdkit import Chem

import topomt as tpm


def make_source(smiles='CCC.CCO.CCC.CCO'):
    """Build the full chemical context of the four selected carbon atoms."""
    # Place the middle atoms of propane and ethanol at tetrahedral corners.
    # Coordinates are in angstroms. The other atoms supply chemical context.
    molecule = Chem.MolFromSmiles(smiles)
    positions = Chem.Conformer(molecule.GetNumAtoms())
    corners = [(4, 4, 4), (4, -4, -4), (-4, 4, -4), (-4, -4, 4)]
    centers = [1, 4, 7, 10]
    for i, (x, y, z) in zip(centers, corners, strict=True):
        positions.SetAtomPosition(i, (x, y, z))
        positions.SetAtomPosition(i - 1, (x - 1.25, y + 0.88, z))
        positions.SetAtomPosition(i + 1, (x + 1.25, y + 0.88, z))
    molecule.AddConformer(positions)
    return msm.convert(molecule, to_form='molsysmt.MolSys')


def measure_sites():
    """Return the original MolSysMT assignment and the TopoMT composition."""
    source = make_source()
    centers = [1, 4, 7, 10]
    topo = tpm.get_topography(
        source,
        selection=centers,
        method='dfnd',
        connectivity_policy='shared_faces',
        wall_chemistry='hydrophobic_sites',
        probe_radius=tpm.pyunitwizard.quantity(1.4, 'angstroms'),
        min_size=0,
        workers=1,
        backend='python',
    )
    (feature_id,) = [fid for fid in topo if topo[fid].feature_type != 'mouth']
    profile = topo.get_feature_wall_profile(feature_id)
    row = profile.hydrophobic_composition(current_system=source)
    return row['sites'], row


if __name__ == '__main__':
    sites, result = measure_sites()
    print(sites['method'], sites['chemical_state_index'])
    print(result['labels']['match']['atom_indices'])
    print(result['labels']['match']['fraction_of_known']['wall'])
