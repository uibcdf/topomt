"""Check the two tunnel fields independently of any junction inference."""

import math

import pytest


def test_chain_counts_parallel_patches_and_one_coplanar_crossing():
    from topomt.dfnd.mouth_profile import _opening_fields

    # Three parallel routes from one region to the next. The final route
    # is a single crossing of a coplanar overlap with two one-sided records.
    graph = dict(
        patches=[
            dict(id=0, region_ids=[9], on_hull=True),
            dict(id=1, region_ids=[11], on_hull=True),
            dict(id=2, region_ids=[9, 11], on_hull=False),
            dict(id=3, region_ids=[9, 11], on_hull=False),
            dict(id=4, region_ids=[9], on_hull=False, seam_ids=[0]),
            dict(id=5, region_ids=[11], on_hull=False, seam_ids=[0]),
        ],
        seams=[dict(id=0, region_ids=[9, 11], patch_ids=[4, 5])],
        openings=[
            dict(id=2, component_id=1, patch_ids=[0]),
            dict(id=6, component_id=1, patch_ids=[1]),
        ],
    )
    comp = dict(id=1, region_ids=[9, 11], opening_ids=[2, 6])
    fields = _opening_fields(graph, comp)
    assert fields[2][9][0] == fields[6][11][0] == 0
    assert fields[6][9][0] == fields[2][11][0] == 1
    assert fields[2][9][1] == pytest.approx(4 / 7)
    assert fields[2][11][1] == pytest.approx(3 / 7)
    assert all(
        math.isclose(sum(field[i][1] for field in fields.values()), 1) for i in (9, 11)
    )


def test_fixed_junction_survives_a_longer_arm_on_a_tree():
    from devtools.benchlab.graph_arms import detour_bands

    for lengths in ((4, 4, 4), (4, 4, 10)):
        adj = {0: set()}
        seeds = {}
        for arm, length in enumerate(lengths):
            tip = 0
            for _ in range(1, length):
                v = len(adj)
                adj[tip].add(v)
                adj[v] = {tip}
                tip = v
            seeds[arm] = {tip}
        result = detour_bands(adj, seeds)
        assert result['first_threshold'] == result['minimum_detour'] == 0
        assert [c['regions'] for c in result['separators']] == [[0]]
        assert result['separators'][0]['diameter_hops'] == 0
        assert (
            detour_bands(adj, {k: seeds[k] for k in (0, 1)})['status']
            == 'two_terminals'
        )


@pytest.mark.parametrize(
    'case,radius,expected_count',
    [('branched_tube_y', 2.4, 3), ('curved_tube_120', 1.4, 2)],
)
def test_public_tunnel_fields_reproduce_the_independent_saved_walk(
    case, radius, expected_count
):
    import json

    from devtools.benchlab.catalog_topology import run
    from devtools.benchlab.junction_walk_study import CASE, SOURCE

    topo = run(case, radius)
    (channel,) = topo.get_features(by='type', value='channel')
    profile = topo.get_channel_mouth_profile(channel.feature_id)
    saved = json.loads(
        (CASE / 'junction_walk_v1/first_exit_results.json').read_bytes()
    )['cases'][case]
    comp_id = str(profile['component_id'])
    walk = saved['components'][comp_id]
    comp = next(
        c
        for c in json.loads(SOURCE.read_bytes())['cases'][case]['graph']['components']
        if str(c['component_id']) == comp_id
    )
    assert len(profile['mouths']) == expected_count
    assert set(profile['mouths']) == topo.children_of(
        channel.feature_id, as_feature_ids=True
    )
    assert set(profile['regions']) == set(walk['fine']['ids'])
    for mouth_id, oid in profile['mouths'].items():
        col = walk['openings'].index(oid)
        for idx, rid in enumerate(walk['fine']['ids']):
            row = profile['regions'][rid]['mouths'][mouth_id]
            assert (
                row['distance_hops'] == comp['per_opening'][str(oid)]['depth'][str(rid)]
            )
            assert row['first_exit_probability'] == pytest.approx(
                walk['fine']['q'][idx][col], abs=1e-11
            )
    first = next(iter(profile['mouths']))
    topo.rename_feature(first, 'custom-mouth')
    assert (
        'custom-mouth' in topo.get_channel_mouth_profile(channel.feature_id)['mouths']
    )
    topo.remove_feature('custom-mouth')
    with pytest.raises(ValueError, match='mouth'):
        topo.get_channel_mouth_profile(channel.feature_id)
