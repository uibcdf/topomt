"""Distinguish carrier contact, regional passage and the registered parent."""

from collections import Counter
from fractions import Fraction

import pytest

import topomt as tpm
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


def _result(radius, *, name='separated_gates', backend='python', **kw):
    return tpm.get_topography(
        str(tpm.systems[name][name + '.pdb']),
        method='dfnd',
        probe_radius=puw.quantity(radius, 'angstroms'),
        connectivity_policy=kw.pop('connectivity_policy', 'shared_faces'),
        dry_adjacency=kw.pop('dry_adjacency', 'positive_area'),
        workers=1,
        backend=backend,
        **kw,
    )


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_gates_separate_passage_owners_despite_shared_carriers(backend):
    mesh_keys = set()
    for radius in (1.0, 1.4):
        topo = _result(radius, backend=backend)
        before = topo.to_records()
        full = topo.dfnd.get_face_contacts()
        mesh_keys.add(full['mesh_key'])
        assert full['result_key'] == topo.dfnd.dfn.parameters['result_key']
        assert full['structure_index'] == 0
        assert full['length_unit'] == 'nm'
        assert full['probe_radius_nm'] == pytest.approx(radius / 10)
        assert len(full['cells']) == 4
        assert {c['face_class'] for c in full['cells'].values()} == {'open'}
        assert Counter(p['kind'] for p in full['pieces'].values()) == {
            'wet_wet': 4,
            'wet_hull': 8,
        }
        # The 4 Å edge of the two central carbon atoms is covered at both
        # radii. Every internal triangle containing it still has a free path.
        centers = topo.dfnd.network.atom_coords
        assert centers[1, 1] - centers[0, 1] == pytest.approx(0.4)
        assert min(topo.dfnd.network.atom_radii[:2]) + radius / 10 > 0.2
        patches = []
        for piece in full['pieces'].values():
            side = piece['sides'][0]
            polygon = {tuple(map(float, map(Fraction, v))) for v in piece['polygon_nm']}
            assert polygon == {tuple(centers[i]) for i in side['atom_indices']}
            if piece['kind'] == 'wet_wet':
                assert {0, 1} <= set(side['atom_indices'])
                assert piece['n_passages'] == 1
                assert side['face_id'] == piece['sides'][1]['face_id']
            assert piece['blocked_support'] == 'complement'
            assert piece['n_passages'] == len(piece['passages'])
            for passage in piece['passages']:
                assert passage['seam_id'] is None
                patches.extend(passage['patch_ids'])
                for s, rid in zip(piece['sides'], passage['region_ids'], strict=True):
                    assert rid in full['cells'][s['tetrahedron_id']]['region_ids']
        assert sorted(patches) == list(range(12 if radius == 1 else 16))

        kind = 'percolating' if radius == 1 else 'pocket'
        features = topo.get_features(by='type', value=kind)
        assert len(features) == (1 if radius == 1 else 2)
        selected = []
        for feature in features:
            view = topo.get_feature_face_contacts(feature.feature_id)
            assert view['component_key'] == feature.component_key
            assert view['mesh_key'] == full['mesh_key']
            assert view['region_ids'] == feature.region_ids
            assert len(view['pieces']) == (12 if radius == 1 else 10)
            internal, exits = set(), []
            for index, piece in view['pieces'].items():
                assert piece['sides'] == full['pieces'][index]['sides']
                assert piece['blocked_support'] == 'complement'
                for hit in piece['passages']:
                    assert hit['component_id'] == view['component_id']
                    assert set(hit['region_ids']) <= set(feature.region_ids)
                    selected.extend(hit['patch_ids'])
                    if hit['opening_id'] is None:
                        internal.add(tuple(piece['sides'][0]['atom_indices']))
                    else:
                        exits.append(hit)
            if radius == 1:
                assert len(internal) == 4 and len(exits) == 8
                assert {e['mouth_id'] for e in exits} == {None}
            else:
                assert {i for _, _, i in internal} in ({2, 3}, {4, 5})
                assert len(exits) == 6
                (mouth,) = topo.children_of(feature.feature_id)
                assert {e['mouth_id'] for e in exits} == {mouth.feature_id}
                assert sorted(e['patch_ids'][0] for e in exits) == sorted(
                    mouth.patch_ids
                )
                assert Counter(
                    (p['n_passages'], len(p['passages']))
                    for p in view['pieces'].values()
                ) == {(2, 1): 4, (1, 0): 2, (1, 1): 4}
        assert sorted(selected) == sorted(patches)
        assert topo.to_records() == before
    assert len(mesh_keys) == 1


@pytest.mark.parametrize('radius,kind', [(1.4, 'wet_hull'), (1.7, 'dry_hull')])
def test_sealed_carrier_is_preserved_without_exits(radius, kind):
    topo = _result(radius, name='regular_tetrahedron')
    full = topo.dfnd.get_face_contacts()
    assert full['cells'][0]['face_class'] == 'sealed'
    assert len(full['pieces']) == 4
    for piece in full['pieces'].values():
        assert piece['kind'] == kind and len(piece['sides']) == 1
        assert piece['passages'] == [] and piece['n_passages'] == 0
        assert piece['blocked_support'] == 'whole'
    if radius == 1.4:
        assert topo.get_feature_face_contacts('VOI-1')['pieces'] == full['pieces']


def test_contacts_require_complete_support_and_follow_renaming():
    topo = _result(1.4)
    with pytest.raises(ValueError):
        topo.get_feature_face_contacts('MOU-1')
    topo.rename_feature('MOU-1', 'exit')
    topo.rename_feature('POC-1', 'right')
    view = topo.get_feature_face_contacts('right')
    assert view['feature_id'] == 'right'
    assert {
        hit['mouth_id'] for p in view['pieces'].values() for hit in p['passages']
    } == {None, 'exit'}
    view['cells'][0]['region_ids'].clear()
    view['pieces'][0]['sides'][0]['atom_indices'].clear()
    assert topo.dfnd.get_face_contacts()['cells'][0]['region_ids']
    topo.remove_feature('exit')
    with pytest.raises(ValueError, match='mouth'):
        topo.get_feature_face_contacts('right')
    topo.dfnd.dfn.region_graph['patches'].pop()
    with pytest.raises(ValueError, match='patch'):
        topo.dfnd.get_face_contacts()
    local = _result(
        1.4,
        name='regular_tetrahedron',
        connectivity_policy='local_capacity',
        dry_adjacency='face',
    )
    with pytest.raises(ValueError, match='shared_faces'):
        local.dfnd.get_face_contacts()


def test_contact_credit_and_optional_recorder(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    topo = _result(1.4)
    with ackredit.session('contacts'):
        view = topo.get_feature_face_contacts('POC-1')
    assert view['source_attribution'] == topo.dfnd.attribution
    assert view['scientific_attribution']['status'] == 'recorded'
    assert {
        r['context']['method'] for r in view['scientific_attribution']['references']
    } == {'component_analysis'}
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    full = topo.dfnd.get_face_contacts()
    assert full['scientific_attribution']['status'] == 'unavailable'
    assert full['source_attribution'] == topo.dfnd.attribution


def test_stale_native_and_public_support_cannot_be_read_as_blocked():
    topo = _result(1.4)
    topo['POC-1'].region_ids = list(topo['POC-2'].region_ids)
    with pytest.raises(ValueError, match='support'):
        topo.get_feature_face_contacts('POC-1')
    graph = topo.dfnd.dfn.region_graph
    node = graph['nodes'][0]
    node['patch_ids'].append(len(graph['patches']))
    with pytest.raises(ValueError, match='patch'):
        topo.dfnd.get_face_contacts()
    node['patch_ids'].pop()
    graph['nodes'][0]['component_id'] = 9999
    with pytest.raises(ValueError, match='owner'):
        topo.dfnd.get_face_contacts()


def test_reading_contact_geometry_is_optional(monkeypatch):
    from topomt.dfnd import face_contacts

    def unexpected(*args, **kw):
        raise AssertionError('Unexpected request for polygon inventory')

    monkeypatch.setattr(face_contacts, '_contact_pieces', unexpected)
    assert _result(1.4).get_feature_depth_profile('POC-1')['openings']


def test_missing_carrier_and_swapped_query_do_not_hide_passages():
    topo = _result(1.4)
    comp = topo.dfnd.dfn.region_graph['components'][0]
    comp['tetrahedron_ids'] = []
    with pytest.raises(ValueError, match='carrier'):
        topo.dfnd.get_face_contacts()
    other = _result(1.0)
    other.dfnd.dfn.region_graph['components'][0]['component_key'] = comp[
        'component_key'
    ]
    with pytest.raises(ValueError, match='query'):
        other.dfnd.get_face_contacts()
