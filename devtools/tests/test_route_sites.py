"""Within-group contrast from a complete graph and a synthetic carbon channel."""

from fractions import Fraction as F
from itertools import product

import molsysmt as msm
import pytest

import topomt as tpm
from devtools.benchlab.route_chemistry import hydrophobic_route
from topomt import pyunitwizard as puw

LEFT = (1, 5, 9, 13)
RIGHT = (2, 6, 10, 14)
SELECTED = tuple(sorted(LEFT + RIGHT))
HALF = F(5, 64)


def _source(flipped):
    chem = pytest.importorskip('rdkit.Chem')
    if not hasattr(msm.physchem, 'get_hydrophobic_sites'):
        pytest.skip('MolSysMT hydrophobic sites are unavailable')
    fragments = ['OCCC' if g in flipped else 'CCCO' for g in range(4)]
    molecule = chem.MolFromSmiles('.'.join(fragments))
    positions = chem.Conformer(molecule.GetNumAtoms())
    for g, (y, z) in enumerate(product((-2.5, 2.5), repeat=2)):
        # Two internal carbons contribute to the geometry. Keep both ends
        # in the full graph for the reference-state assignment.
        for k, (x, dy) in enumerate(
            [(-1.38, 1.3), (-0.78125, 0), (0.78125, 0), (1.38, -1.3)]
        ):
            positions.SetAtomPosition(4 * g + k, (x, y + dy, z))
    molecule.AddConformer(positions)
    source = msm.convert(molecule, to_form='molsysmt.MolSys')
    owners = msm.get(source, element='atom', molecule_index=True)
    assert tuple(owners) == tuple(i // 4 for i in range(16))
    # Move the same molecular ownership onto four identically named groups.
    source.topology.set_atom_molecules(None)
    source.topology.reset_groups(n_groups=4)
    source.topology.groups['molecule_index'] = owners[::4]
    source.topology.atoms['group_index'] = owners
    source.topology.groups['group_id'] = ['1', '2', '3', '4']
    source.topology.groups['group_name'] = ['propanol'] * 4
    assert list(msm.get(source, element='atom', molecule_index=True)) == list(owners)
    return source


def _capture(source):
    return tpm.get_topography(
        source,
        selection=list(reversed(SELECTED)),
        hydrogen_policy='include',
        method='dfnd',
        wall_chemistry='hydrophobic_sites',
        connectivity_policy='shared_faces',
        probe_radius=puw.quantity(1.4, 'angstroms'),
        backend='python',
        workers=1,
        min_size=0,
    )


def _path():
    return puw.quantity([[-HALF, 0, 0], [HALF, 0, 0]], 'nm')


def test_reorienting_one_or_all_groups_changes_local_chemistry_at_fixed_wall():
    keys = set()
    chemical_keys = set()
    for flipped in ((), (2,), (0, 1, 2, 3)):
        source = _source(flipped)
        topo = _capture(source)
        (parent,) = topo.get_features(by='type', value='channel')
        fid = parent.feature_id
        result = hydrophobic_route(
            topo, fid, _path(), objective='axial', current_system=source
        )
        wall, local = result['wall'], result['route']
        assert wall['source_check'] == 'verified'
        assert wall['source_id'] == local['source_id'] == topo.input_context.source_id
        assert local['label_source'] == wall['sites']['method_definition']
        assert local['clearance']['mesh_key'] == wall['mesh_key']
        assert local['clearance']['result_key'] == wall['result_key']
        assert tuple(wall['selected_atom_indices']) == SELECTED
        assert wall['sites']['atom_source_indices'].tolist() == list(range(16))
        assert wall['sites']['attribution']['items']
        assert tpm.get_attribution(local) and tpm.get_attribution(wall)
        keys.add((wall['mesh_key'], wall['result_key']))
        chemical_keys.add(wall['chemical_graph_key'])
        matches = {RIGHT[g] if g in flipped else LEFT[g] for g in range(4)}
        assert set(wall['labels']['match']['atom_indices']) == matches
        for weight in ('count', 'wall', 'contact'):
            assert wall['labels']['match']['fraction_of_known'][weight][
                'value'
            ] == pytest.approx(0.5)
        profile = local['profile']
        assert profile['coverage'] == (1, 1)
        assert profile['by_label_nm'] == {
            'match': (HALF, HALF),
            'unmatched': (HALF, HALF),
        }
        _, center, _ = profile['stations']
        assert center['atom_indices'] == SELECTED
        assert set(center['by_label']['match']) == matches
        assert len(profile['spans']) == 2

        # An independent public query clips the actual wall on each side.
        # Perpendicular bisectors between paired carbons all lie at x=0.
        cut = topo.get_feature_route_access(
            fid,
            _path(),
            intervals=[(0, 0, 0.5), (0, 0.5, 1)],
            include_boundary=True,
            backend='python',
        )
        groups = msm.get(source, element='atom', group_index=True)
        for ids, span, slab in zip(
            (LEFT, RIGHT), profile['spans'], cut['intervals'], strict=True
        ):
            assert span['length_nm'] == (HALF, HALF)
            assert span['atom_indices'] == ids
            assert {groups[i] for i in ids} == set(range(4))
            assert set(span['by_label'].get('match', ())) == matches.intersection(ids)
            parts = slab['boundary']['wall']['atoms']
            assert set(parts) == set(ids)
            for weight in ('wall', 'contact'):
                areas = {}
                for i, part in parts.items():
                    assert part[weight]['status'] == 'bounded'
                    assert (
                        part[weight]['interval'] == wall['atoms'][i][weight]['interval']
                    )
                    areas[i] = puw.get_value(part[weight]['area'], to_unit='nm**2')
                fraction = sum(areas[i] for i in parts if i in matches) / sum(
                    areas.values()
                )
                assert fraction == pytest.approx(
                    len(matches.intersection(ids)) / 4, abs=1e-12
                )
    assert len(keys) == 1
    assert len(chemical_keys) == 3


def test_reuse_checks_the_source_without_repeating_recognition(monkeypatch):
    source = _source(())
    topo = _capture(source)
    (parent,) = topo.get_features(by='type', value='channel')

    def unexpected(*args, **kwargs):
        pytest.fail('Site recognition already ran on the captured graph')

    monkeypatch.setattr(msm.physchem, 'get_hydrophobic_sites', unexpected)
    with pytest.raises(ValueError, match='full source'):
        hydrophobic_route(
            topo, parent.feature_id, _path(), objective='axial', current_system=None
        )
    measured = hydrophobic_route(
        topo,
        parent.feature_id,
        _path(),
        objective='axial',
        current_system=msm.copy(source),
    )
    assert measured['wall']['source_check'] == 'verified'
    with pytest.raises(ValueError, match='chemical'):
        hydrophobic_route(
            topo,
            parent.feature_id,
            _path(),
            objective='axial',
            current_system=_source((0,)),
        )
