"""Follow strict openings and depth into the registered feature map."""

import pytest

import topomt as tpm
from tests.test_benchlab_public_topography import molecular_input
from topomt import pyunitwizard as puw
from topomt.features import Pocket


def _result(name, probe, **options):
    system, selection, *_ = molecular_input(name)
    return tpm.get_topography(
        system,
        selection=selection,
        method='dfnd',
        connectivity_policy='shared_faces',
        probe_radius=puw.quantity(probe, 'angstroms'),
        backend='python',
        workers=1,
        **options,
    )


@pytest.mark.parametrize(
    'case,probe,kind,openings,children',
    [
        ('regular_tetrahedron', 1.2, 'percolating', 4, 0),
        ('regular_tetrahedron', 1.4, 'void', 0, 0),
        ('shell_with_opening', 1.4, 'pocket', 1, 1),
        ('closed_shell', 1.4, 'void', 0, 0),
    ],
)
def test_registered_depth_distinguishes_enclosure_from_unpromoted_openings(
    case, probe, kind, openings, children
):
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        topo = _result(case, probe)
        (feature,) = topo.get_features(by='type', value=kind)
        before = topo.to_records()
        result = topo.get_feature_depth_profile(feature.feature_id)
        assert topo.to_records() == before
        assert result['length_unit'] == 'nm'
        assert result['probe_radius_nm'] == pytest.approx(probe / 10)
        assert result['feature_id'] == feature.feature_id
        assert result['feature_type'] == kind
        assert result['result_key'] == topo.dfnd.dfn.parameters['result_key']
        assert result['component_key'] == feature.component_key
        assert len(result['openings']) == openings
        assert len(topo.children_of(feature.feature_id)) == children
        graph = topo.dfnd.dfn.region_graph
        assert set(result['regions']) == set(feature.region_ids)
        assert result['distance_unit'] == 'interior_crossings'
        assert result['status'] == ('open' if openings else 'enclosed')
        tree = topo.dfnd.analyze_component(result['component_id']).bottom_up()
        for rid, region in result['regions'].items():
            assert region['witness_nm'] == graph['nodes'][rid]['witness_nm']
            assert region['tetrahedron_id'] == graph['nodes'][rid]['tetrahedron_id']
            if openings:
                assert region['depth_hops'] == tree['depths'][rid]
            else:
                assert region['depth_hops'] is None
        if not openings:
            assert result['max_depth_hops'] is None
            assert result['deepest_region_ids'] == []
            return
        assert result['max_depth_hops'] == max(tree['depths'].values())
        assert result['deepest_region_ids'] == sorted(
            i for i, d in tree['depths'].items() if d == result['max_depth_hops']
        )
        if kind == 'percolating':
            assert result['max_depth_hops'] == 0
        for opening in result['openings'].values():
            assert opening['patch_ids'] and opening['region_ids']
            assert all(
                result['regions'][i]['depth_hops'] == 0 for i in opening['region_ids']
            )
            if children:
                mouth = topo[opening['mouth_id']]
                assert set(mouth.atom_indices) == set(opening['atom_indices'])
                assert mouth.patch_ids == opening['patch_ids']
                assert topo.parents_of(mouth.feature_id) == {feature}
            else:
                assert opening['mouth_id'] is None


@pytest.mark.parametrize(
    'name,radius,deepest_count',
    [('thin_tube_r35', 1.4, 1), ('branched_tube_y', 2.4, 2)],
)
def test_channel_uses_nearest_opening_and_keeps_all_ties(name, radius, deepest_count):
    from devtools.benchlab.catalog_topology import run

    topo = run(name, radius)
    (channel,) = topo.get_features(by='type', value='channel')
    profile = topo.get_feature_depth_profile(channel.feature_id)
    per_exit = topo.get_channel_mouth_profile(channel.feature_id)
    assert {v['mouth_id']: k for k, v in profile['openings'].items()} == per_exit[
        'mouths'
    ]
    assert len(profile['deepest_region_ids']) == deepest_count
    for i, row in per_exit['regions'].items():
        assert profile['regions'][i]['depth_hops'] == min(
            v['distance_hops'] for v in row['mouths'].values()
        )


def test_depth_profile_is_detached_and_requires_the_registered_opening_support():
    topo = _result('shell_with_opening', 1.4)
    (mouth,) = topo.get_features(by='type', value='mouth')
    (owner,) = topo.parents_of(mouth.feature_id)
    with pytest.raises(ValueError):
        topo.get_feature_depth_profile(mouth.feature_id)
    topo.rename_feature(owner.feature_id, 'well')
    topo.rename_feature(mouth.feature_id, 'entry')
    result = topo.get_feature_depth_profile('well')
    (entry,) = result['openings'].values()
    assert entry['mouth_id'] == 'entry'
    entry['patch_ids'].clear()
    next(iter(result['regions'].values()))['witness_nm'].clear()
    assert mouth.patch_ids
    assert next(iter(topo.get_feature_depth_profile('well')['regions'].values()))[
        'witness_nm'
    ]
    old = mouth.patch_ids
    mouth.patch_ids = []
    with pytest.raises(ValueError, match='mouth'):
        topo.get_feature_depth_profile('well')
    mouth.patch_ids = old
    topo.remove_feature('entry')
    with pytest.raises(ValueError, match='mouth'):
        topo.get_feature_depth_profile('well')


def test_missing_filtered_and_foreign_results_cannot_acquire_depth():
    topo = _result('shell_with_opening', 1.4, min_size=1000)
    assert not topo
    with pytest.raises(ValueError):
        topo.get_feature_depth_profile('POC-1')
    for source in ('CASTp', 'dfnd'):
        topo = tpm.Topography(features=[Pocket(feature_id='foreign', source=source)])
        with pytest.raises(ValueError, match='DFND'):
            topo.get_feature_depth_profile('foreign')


def test_depth_rejects_local_capacity_and_changed_parent_membership():
    system, selection, *_ = molecular_input('closed_shell')
    local = tpm.get_topography(
        system, selection=selection, method='dfnd', connectivity_policy='local_capacity'
    )
    with pytest.raises(ValueError, match='shared_faces'):
        local.get_feature_depth_profile(next(iter(local)))
    strict = _result('closed_shell', 1.4)
    parent = next(iter(strict.values()))
    parent.region_ids = []
    with pytest.raises(ValueError, match='support'):
        strict.get_feature_depth_profile(parent.feature_id)


def test_depth_reuses_captured_source_and_credits_component_analysis():
    ackredit = pytest.importorskip('ackredit')
    topo = _result('regular_tetrahedron', 1.2)
    feature = next(iter(topo.values()))
    with ackredit.session('depth'):
        result = topo.get_feature_depth_profile(feature.feature_id)
    assert result['source_attribution'] == topo.dfnd.attribution
    credit = tpm.get_attribution(result)
    assert credit is not None and credit['status'] == 'recorded'
    assert {
        r['context']['method'] for r in result['scientific_attribution']['references']
    } == {'component_analysis'}


def test_depth_survives_unavailable_recorder(monkeypatch):
    from topomt import _ackredit

    topo = _result('shell_with_opening', 1.4)
    (feature,) = topo.get_features(by='type', value='pocket')
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    profile = topo.get_feature_depth_profile(feature.feature_id)
    assert profile['max_depth_hops'] == 8
    assert profile['scientific_attribution']['status'] == 'unavailable'
    assert profile['source_attribution'] == topo.dfnd.attribution


@pytest.mark.parametrize(
    'name,probe,kind,depths,openings,registered',
    [
        ('pathological_perfect_cube', 0.4, 'percolating', [(160, 2, 4)], 49, 0),
        ('pathological_jittered_cube', 0.4, 'channel', [(468, 8, 1)], 49, 49),
        ('surface_groove', 1.4, 'pocket', [(64, 4, 5)], 1, 1),
        ('surface_groove', 2.2, 'pocket', [(33, 4, 1)], 1, 1),
        ('blind_well_d6_r6', 1.4, 'pocket', [(31, 6, 1)], 1, 1),
        ('blind_well_d6_r6', 2.2, 'pocket', [(7, 4, 1), (21, 4, 5)], 2, 2),
    ],
)
def test_each_parent_recovers_its_own_exits(
    name, probe, kind, depths, openings, registered
):
    from devtools.benchlab import catalog_topology as catalog

    topo = catalog.run(name, probe)
    receipt = catalog.read_reference(name)
    (ref,) = [
        row for row in receipt['profiles'] if float(row['probe_angstroms']) == probe
    ]
    catalog.inspect(topo, receipt, ref)
    profiles = [
        topo.get_feature_depth_profile(f.feature_id)
        for f in topo.get_features(by='type', value=kind)
    ]
    assert (
        sorted(
            (len(p['regions']), p['max_depth_hops'], len(p['deepest_region_ids']))
            for p in profiles
        )
        == depths
    )
    links = set()
    members: set[int] = set()
    count = 0
    for profile in profiles:
        assert profile['status'] == 'open'
        assert members.isdisjoint(profile['regions'])
        members.update(profile['regions'])
        for link in profile['openings'].values():
            count += 1
            assert set(link['region_ids']) <= profile['regions'].keys()
            if link['mouth_id'] is not None:
                assert topo.parents_of(link['mouth_id'], as_feature_ids=True) == {
                    profile['feature_id']
                }
                links.add(link['mouth_id'])
    assert count == openings and len(links) == registered
    assert links == topo.get_features(by='type', value='mouth', as_feature_ids=True)
