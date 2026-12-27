"""Group-scale controls with known coverage in the original atom namespace."""

import pickle
from copy import deepcopy
from fractions import Fraction as F

import molsysmt as msm
import numpy as np
import pytest

import topomt as tpm
from devtools.benchlab.mapped_wall_polarity import capture_polarity
from topomt import _ackredit
from topomt import pyunitwizard as puw


def _credit(row):
    credit = tpm.get_attribution(row)
    assert credit is not None
    return credit


@pytest.fixture(scope='module')
def control():
    source = msm.native.MolSys(n_atoms=12, n_groups=4)
    source.topology.atoms['atom_type'] = ['C'] * 12
    source.topology.atoms['group_index'] = [i // 3 for i in range(12)]
    source.topology.groups['group_name'] = ['ALA', 'ASP', 'ALA', 'DUM']
    source.topology.groups['group_id'] = ['101', '102', '103', '104']
    xyz = np.zeros((1, 12, 3))
    xyz[0, 1::3] = [(4, 4, 4), (4, -4, -4), (-4, 4, -4), (-4, -4, 4)]
    source.structures.append(coordinates=puw.quantity(xyz, 'angstroms'))
    topo = tpm.get_topography(
        source,
        selection=[10, 7, 4, 1],
        hydrogen_policy='include',
        method='dfnd',
        probe_radius=puw.quantity(1.4, 'angstroms'),
        connectivity_policy='shared_faces',
        backend='python',
        min_size=0,
        workers=1,
    )
    (fid,) = [i for i in topo if topo[i].feature_type != 'mouth']
    return topo, fid, source


@pytest.mark.parametrize(
    ('scale', 'mean', 'doi'),
    [
        ('zimmerman', F('49.7') / 3, '10.1016/0022-5193(68)90069-6'),
        ('grantham', F('29.2') / 3, '10.1126/science.185.4154.862'),
    ],
)
def test_repeated_groups_and_scale_attribution(control, scale, mean, doi):
    ackredit = pytest.importorskip('ackredit')
    topo, fid, source = control
    with ackredit.session('wall groups'), ackredit.capture('scale') as recorder:
        saved = capture_polarity(topo, fid, source, scale=scale)
    result = saved.read(current_system=msm.copy(source))
    assert result['source_check'] == 'verified'
    assert result['scale'] == scale
    assert result['software_version'] == msm.__version__
    assert result['state_index'] == 0
    assert result['group_scores'] == {
        '0': F('8.1') if scale == 'grantham' else 0,
        '1': 13 if scale == 'grantham' else F('49.7'),
        '2': F('8.1') if scale == 'grantham' else 0,
    }
    rows = result['groups']
    assert [(g['index'], g['id'], g['name'], g['wall_atom_indices']) for g in rows] == [
        (0, '101', 'ALA', (1,)),
        (1, '102', 'ASP', (4,)),
        (2, '103', 'ALA', (7,)),
        (3, '104', 'DUM', (10,)),
    ]
    wall = result['composition']
    assert topo.input_context.selection == (10, 7, 4, 1)
    assert tuple(topo.input_context.atom_indices) == (1, 4, 7, 10)
    assert wall['feature_id'] == fid
    assert wall['source_id'] == topo.input_context.source_id
    assert wall['unknown']['atom_indices'] == (10,)
    assert tuple(wall['labels']) == ('0', '1', '2')
    assert set(result['mean']) == {'count', 'wall', 'contact'}
    for weight, (lo, hi) in result['mean'].items():
        assert lo <= mean <= hi and hi - lo < F(1, 10**12)
        assert wall['coverage'][weight]['value'] == pytest.approx(0.75, abs=1e-12)
        for group in wall['labels'].values():
            assert group['fraction_of_known'][weight]['value'] == pytest.approx(
                1 / 3, abs=1e-12
            )
    refs = _credit(result)['references']
    assert [r['item']['doi'] for r in refs if 'doi' in r['item']] == [doi]
    assert any(r['item'].get('version') == msm.__version__ for r in refs)
    assert 'doi:' + doi in {r['id'] for r in recorder.attribution.to_dict()['items']}
    assert _credit(wall)['references']
    assert wall['wall_attribution']['references']


def test_changed_annotation_at_fixed_geometry_and_saved_read(control, monkeypatch):
    topo, fid, source = control
    first = capture_polarity(topo, fid, source, scale='zimmerman')
    saved = pickle.loads(pickle.dumps(first))
    other = msm.copy(source)
    other.topology.groups['group_name'] = ['ALA', 'GLY', 'ALA', 'DUM']
    changed = capture_polarity(topo, fid, other, scale='zimmerman').read()
    assert set(changed['mean'].values()) == {(0, 0)}
    monkeypatch.setattr(
        msm.physchem, 'get_polarity', lambda *a, **k: pytest.fail('rescored')
    )
    for snapshot in (first, saved):
        with pytest.raises(ValueError, match='group'):
            snapshot.read(current_system=other)
        original = snapshot.read()
        assert original['source_check'] == 'historical'
        assert original['mean']['count'][0] > 0
        for key in (
            'feature_id',
            'component_key',
            'result_key',
            'mesh_key',
            'coverage',
        ):
            assert original['composition'][key] == changed['composition'][key]
        original['scientific_attribution']['references'].clear()
        original['group_scores'].clear()
        verified = snapshot.read(current_system=source)
        assert verified['group_scores']['1'] == F('49.7')
        assert _credit(verified)['references']


def test_mapping_state_and_geometry_checks(control):
    topo, fid, source = control
    saved = capture_polarity(topo, fid, source, scale='grantham')
    for column, values in (
        ('group_index', [2] * 3 + [1] * 3 + [0] * 3 + [3] * 3),
        ('group_id', ['103', '102', '101', '104']),
    ):
        other = msm.copy(source)
        table = (
            other.topology.atoms if column == 'group_index' else other.topology.groups
        )
        table[column] = values
        with pytest.raises(ValueError, match='group'):
            saved.read(current_system=other)
    other = msm.copy(source)
    states = msm.convert(other, to_form='molsysmt.ChemicalStatesDict')
    payload = states.to_dict(copy=False)
    payload['states'].append(deepcopy(payload['states'][0]))
    payload['states'][1]['state_id'] = 'alternative'
    payload['reference_chemical_state_index'] = 1
    other.chemical_states = msm.convert(states, to_form='molsysmt.ChemicalStates')
    with pytest.raises(ValueError, match='reference'):
        saved.read(current_system=other)
    other = msm.copy(source)
    xyz = puw.get_value(msm.get(other, coordinates=True), to_unit='nm').copy()
    xyz[0, 1, 0] += 0.02
    other.structures.coordinates = puw.quantity(xyz, 'nm')
    with pytest.raises(ValueError, match='geometry'):
        saved.read(current_system=other)
    with pytest.raises(ValueError, match='geometry'):
        capture_polarity(topo, fid, other, scale='grantham')


def test_missing_annotations_have_no_score_or_execution_credit(control, monkeypatch):
    topo, fid, source = control
    other = msm.copy(source)
    other.topology.groups['group_name'] = [None, 'dum', 'X', 'DUM']
    monkeypatch.setattr(
        msm.physchem, 'get_polarity', lambda *a, **k: pytest.fail('lookup')
    )
    row = capture_polarity(topo, fid, other, scale='zimmerman').read()
    assert row['composition']['known']['count'] == 0
    assert row['composition']['coverage']['wall']['value'] == 0
    assert set(row['mean'].values()) == {None}
    assert row['scale'] == 'zimmerman' and tpm.get_attribution(row) is None


def test_only_wall_groups_scored_and_count_is_per_lining_atom(control):
    topo, fid, source = control
    other = msm.copy(source)
    other.topology.atoms['group_index'] = [0] * 5 + [1] + [2] * 3 + [3] * 3
    other.topology.groups['group_name'] = ['ALA', 'UNSUPPORTED', 'ASP', None]
    row = capture_polarity(topo, fid, other, scale='zimmerman').read()
    assert row['group_scores'] == {'0': 0, '2': F('49.7')}
    assert row['composition']['labels']['0']['atom_indices'] == (1, 4)
    assert row['composition']['unknown']['atom_indices'] == (10,)
    lo, hi = row['mean']['count']
    assert lo <= F('49.7') / 3 <= hi < F('49.7') / 2


def test_failed_table_receiving_earns_no_scale_credit(control, monkeypatch):
    ackredit = pytest.importorskip('ackredit')
    topo, fid, source = control
    monkeypatch.setattr(msm.physchem, 'get_polarity', lambda *a, **k: [42])
    with ackredit.session('failed lookup'), ackredit.capture('scale') as recorder:
        with pytest.raises(ValueError, match='zip'):
            capture_polarity(topo, fid, source, scale='grantham')
    assert 'doi:10.1126/science.185.4154.862' not in {
        item['id'] for item in recorder.attribution.to_dict()['items']
    }


@pytest.mark.parametrize('invalid', ['unknown', None])
def test_reject_unrecognized_scale(control, invalid):
    topo, fid, source = control
    with pytest.raises(ValueError, match='scale'):
        capture_polarity(topo, fid, source, scale=invalid)


def test_optional_failure_keeps_the_scale_reference(control, monkeypatch):
    topo, fid, source = control
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    result = capture_polarity(topo, fid, source, scale='grantham').read()
    evidence = _credit(result)
    assert evidence['status'] == 'unavailable'
    assert any(
        e['item'].get('doi') == '10.1126/science.185.4154.862'
        for e in evidence['references']
    )
