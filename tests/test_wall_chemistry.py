"""Bind one full-source assignment to the wall of the actual selection."""

import pickle
from copy import deepcopy

import molsysmt as msm
import numpy as np
import pytest

import topomt as tpm
from tests.test_dfnd_documentation import example_module
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError


@pytest.fixture
def source():
    pytest.importorskip('rdkit.Chem')
    if not hasattr(msm.physchem, 'get_hydrophobic_sites'):
        pytest.skip('MolSysMT hydrophobic sites are unavailable')
    return example_module('wall_sites.py').make_source()


def _profile(source, **kwargs):
    topo = tpm.get_topography(
        source,
        selection=[10, 7, 4, 1],
        method='dfnd',
        connectivity_policy='shared_faces',
        backend='python',
        workers=1,
        **kwargs,
    )
    (fid,) = [i for i in topo if topo[i].feature_type != 'mouth']
    return topo, topo.get_feature_wall_profile(fid)


def test_capture_is_opt_in_and_keeps_mesh_and_result(source, monkeypatch):
    original = msm.physchem.get_hydrophobic_sites
    calls = []

    def observe(full, **kwargs):
        calls.append(msm.get(full, n_atoms=True))
        return original(full, **kwargs)

    monkeypatch.setattr(msm.physchem, 'get_hydrophobic_sites', observe)
    _, plain = _profile(source)
    with pytest.raises(ValueError, match='wall_chemistry'):
        plain.hydrophobic_composition()
    assert not calls
    topo, wall = _profile(source, wall_chemistry='hydrophobic_sites')
    assert calls == [12]
    saved = pickle.dumps(wall)
    first = wall.hydrophobic_composition(current_system=msm.copy(source))
    assert first['source_check'] == 'verified'
    assert first['source_id'] == topo.input_context.source_id
    assert first['sites']['chemical_state_index'] == 0
    assert first['sites']['attribution']['items']
    assert first['sites']['method'] == 'smarts_hydrophobic_atoms'
    assert first['sites']['software']['rdkit']
    assert first['sites']['atom_source_indices'].tolist() == list(range(12))
    assert first['selected_atom_indices'] == tuple(topo.input_context.atom_indices)
    patches = topo.get_feature_wall_patches(
        first['feature_id'],
        first['labels']['match']['atom_indices'],
        source_id=first['source_id'],
    )
    assert {p['atom_indices'] for p in patches['patches']} == {(1,), (7,)}
    assert len(patches['patches']) == 2
    manual = plain.composition({}, label_source='missing')
    for key in ('mesh_key', 'result_key', 'component_key'):
        assert first[key] == manual[key]
    first['sites']['hydrophobic_atom_indices'][:] = -1
    first['sites']['attribution'].clear()
    for profile in (wall, pickle.loads(saved)):
        row = profile.hydrophobic_composition()
        assert row['source_check'] == 'historical'
        assert row['sites']['attribution']['items']
        assert row['sites']['hydrophobic_atom_indices'].tolist() == [1, 7]
        assert row['labels']['match']['atom_indices'] == (1, 7)
        assert row['labels']['unmatched']['atom_indices'] == (4, 10)
        assert row['unknown']['count'] == 0
        assert tpm.get_attribution(row)['references']
    assert calls == [12]


def test_outside_selection_change_keeps_geometry_but_invalidates_sites(source):
    _, wall = _profile(source, wall_chemistry='hydrophobic_sites')
    other = example_module('wall_sites.py').make_source('CCO.CCC.CCO.CCC')
    _, changed = _profile(other, wall_chemistry='hydrophobic_sites')
    before = wall.hydrophobic_composition()
    after = changed.hydrophobic_composition()
    assert before['mesh_key'] == after['mesh_key']
    assert before['result_key'] == after['result_key']
    assert before['chemical_graph_key'] != after['chemical_graph_key']
    assert after['labels']['match']['atom_indices'] == (4, 10)
    with pytest.raises(ValueError, match='chemical'):
        wall.hydrophobic_composition(current_system=other)
    assert wall.hydrophobic_composition()['labels']['match']['atom_indices'] == (1, 7)


def test_current_use_rechecks_selected_coordinates_and_radii(source, monkeypatch):
    _, wall = _profile(source, wall_chemistry='hydrophobic_sites')
    moved = msm.copy(source)
    coords = puw.get_value(msm.get(moved, coordinates=True), to_unit='nm').copy()
    coords[0, 1, 0] += 0.02
    moved.structures.coordinates = puw.quantity(coords, 'nm')
    with pytest.raises(ValueError, match='geometry'):
        wall.hydrophobic_composition(current_system=moved)
    original = msm.physchem.get_atomic_radius
    monkeypatch.setattr(
        msm.physchem, 'get_atomic_radius', lambda *a, **kw: original(*a, **kw) * 1.125
    )
    with pytest.raises(ValueError, match='geometry'):
        wall.hydrophobic_composition(current_system=source)


def test_reference_switch_and_missing_connectivity_are_distinct(source):
    _, wall = _profile(source, wall_chemistry='hydrophobic_sites')
    states = msm.convert(source, to_form='molsysmt.ChemicalStatesDict')
    record = states.to_dict(copy=False)
    record['states'].append(deepcopy(record['states'][0]))
    record['states'][1]['state_id'] = 'alternative'
    record['reference_chemical_state_index'] = 1
    source.chemical_states = msm.convert(states, to_form='molsysmt.ChemicalStates')
    with pytest.raises(ValueError, match='chemical'):
        wall.hydrophobic_composition(current_system=source)
    _, new = _profile(source, wall_chemistry='hydrophobic_sites')
    assert new.hydrophobic_composition()['sites']['chemical_state_index'] == 1
    assert new.hydrophobic_composition()['chemical_state_id'] == 'alternative'
    record['states'][1]['connectivity_completeness'] = 'partial'
    source.chemical_states = msm.convert(states, to_form='molsysmt.ChemicalStates')
    with pytest.raises(msm.StructuralInconsistencyError):
        _profile(source, wall_chemistry='hydrophobic_sites')
    assert wall.hydrophobic_composition()['sites']['chemical_state_index'] == 0


def test_bond_edit_and_second_frame_keep_their_own_evidence(source, monkeypatch):
    _, wall = _profile(source, wall_chemistry='hydrophobic_sites')
    same_elements = example_module('wall_sites.py').make_source('C=CC.CCO.CCC.CCO')
    with pytest.raises(ValueError, match='chemical'):
        wall.hydrophobic_composition(current_system=same_elements)
    second = msm.copy(source)
    second.structures.coordinates = second.structures.coordinates + puw.quantity(
        0.1, 'nm'
    )
    msm.append_structures(source, second, in_place=True)
    _, other = _profile(source, structure_indices=1, wall_chemistry='hydrophobic_sites')
    current = other.hydrophobic_composition(current_system=source)
    assert current['structure_index'] == 1
    assert (
        current['chemical_graph_key']
        == wall.hydrophobic_composition()['chemical_graph_key']
    )
    monkeypatch.delattr(msm.physchem, 'get_hydrophobic_sites')
    assert other.hydrophobic_composition()['sites']['chemical_state_index'] == 0
    with pytest.raises(NotImplementedError, match='get_hydrophobic_sites'):
        _profile(source, wall_chemistry='hydrophobic_sites')


def test_saved_capture_preserves_assignment_without_retyping(source, monkeypatch):
    ackredit = pytest.importorskip('ackredit')
    with ackredit.session('capture-sites'):
        topo, wall = _profile(source, wall_chemistry='hydrophobic_sites')
    fid = wall.hydrophobic_composition()['feature_id']
    saved = pickle.dumps(topo)
    monkeypatch.setattr(
        msm.physchem,
        'get_hydrophobic_sites',
        lambda *a, **kw: pytest.fail('Reader repeated site assignment'),
    )
    monkeypatch.setattr(tpm._ackredit, 'backend', lambda: None)
    restored = pickle.loads(saved).get_feature_wall_profile(fid)
    row = restored.hydrophobic_composition()
    assert row['sites']['attribution']['items']
    assert tpm.get_attribution(row)['status'] == 'unavailable'


@pytest.mark.parametrize(
    'key,invalid',
    [
        ('chemical_state_index', 1),
        ('selected_atom_indices', np.array([1, 4, 7])),
        ('hydrophobic_atom_indices', np.array([0])),
        ('method', 'alternative'),
        ('evidence', {}),
        ('atom_source_indices', np.arange(4)),
    ],
)
def test_inconsistent_owner_data_fail_closed(source, monkeypatch, key, invalid):
    original = msm.physchem.get_hydrophobic_sites

    def partial(*args, **kwargs):
        return {**original(*args, **kwargs), key: invalid}

    monkeypatch.setattr(msm.physchem, 'get_hydrophobic_sites', partial)
    with pytest.raises(ValueError, match='assignment'):
        _profile(source, wall_chemistry='hydrophobic_sites')


def test_no_match_is_a_measured_zero(source):
    other = example_module('wall_sites.py').make_source('CCO.CCO.CCO.CCO')
    _, wall = _profile(other, wall_chemistry='hydrophobic_sites')
    row = wall.hydrophobic_composition(current_system=other)
    assert row['labels']['match']['count'] == 0
    assert row['labels']['match']['fraction_of_known']['wall']['value'] == 0
    assert row['coverage']['wall']['value'] == 1
    assert 'polar' not in row['labels']
    with pytest.raises(ArgumentError):
        _profile(source, wall_chemistry='polar')
