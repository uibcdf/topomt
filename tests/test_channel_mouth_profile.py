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
    with pytest.raises(ValueError, match='channel'):
        topo.get_channel_mouth_profile(first)
    topo.rename_feature(first, 'custom-mouth')
    assert (
        'custom-mouth' in topo.get_channel_mouth_profile(channel.feature_id)['mouths']
    )
    topo.remove_feature('custom-mouth')
    with pytest.raises(ValueError, match='mouth'):
        topo.get_channel_mouth_profile(channel.feature_id)


def test_same_region_at_two_mouths_keeps_patch_multiplicities():
    from topomt.dfnd.mouth_profile import _opening_fields

    graph = dict(
        patches=[dict(id=i, region_ids=[7], on_hull=True) for i in range(3)],
        seams=[],
        openings=[
            dict(id=11, component_id=1, patch_ids=[0]),
            dict(id=12, component_id=1, patch_ids=[1, 2]),
        ],
    )
    comp = dict(id=1, region_ids=[7], opening_ids=[11, 12])
    fields = _opening_fields(graph, comp)
    assert fields[11][7] == (0, pytest.approx(1 / 3))
    assert fields[12][7] == (0, pytest.approx(2 / 3))


def test_ineligible_channels_cannot_acquire_a_graph_profile():
    from types import SimpleNamespace

    import topomt as tpm
    from topomt.features import Channel

    for method in ('CASTp', 'dfnd'):
        topo = tpm.Topography(features=[Channel(feature_id='through', source=method)])
        if method == 'dfnd':
            topo.dfnd = SimpleNamespace(dfn=SimpleNamespace(region_graph=None))
        with pytest.raises(ValueError, match='DFND'):
            topo.get_channel_mouth_profile('through')


def test_branched_channel_reuses_graph_and_credits_the_sparse_solve():
    import topomt as tpm
    from devtools.benchlab.catalog_topology import run
    from topomt.features import BranchedChannel

    ackredit = pytest.importorskip('ackredit')
    topo = run('branched_tube_y', 2.4)
    (channel,) = topo.get_features(by='type', value='channel')
    # The catalogue currently returns a Channel for this Y. Exercise the other
    # registered kind with the same support and the same three public relations.
    branched = BranchedChannel(
        feature_id=channel.feature_id,
        source=channel.source,
        component_key=channel.component_key,
    )
    topo.replace_feature(channel.feature_id, branched)
    with ackredit.session('tunnel profile'):
        result = topo.get_channel_mouth_profile(branched.feature_id)
        uses = tpm.get_attribution(result)['references']
        assert len(result['mouths']) == 3
        assert any(
            u['context']['method'] == 'scipy' and 'executed_software' in u['roles']
            for u in uses
        )
        assert any(
            u['context']['method'] == 'qhull' and u['roles'] == ['reused_result']
            for u in uses
        )
        assert ackredit.get_attribution().to_dict()['items']


def test_graph_extension_moves_the_balanced_starter_away_from_the_tree_junction():
    from devtools.benchlab.graph_arms_study import _experiment

    edges = [(0, 1), (1, 2), (2, 3), (0, 4), (4, 5), (5, 6), (0, 7), (7, 8), (8, 9)]
    exits = [(3, 1), (6, 2), (9, 3)]
    original, before, _ = _experiment(edges, exits, 3, 0)
    changed, after, error = _experiment(edges, exits, 3, 6)
    assert before == after and before['minimum_regions'] == [0]
    assert original[0]['first_exit'] == pytest.approx([1 / 3] * 3)
    assert changed[0]['first_exit'] == pytest.approx([5 / 12, 5 / 12, 1 / 6])
    assert changed[8]['first_exit'] == pytest.approx([1 / 3] * 3)
    assert error < 1e-12


def test_frozen_graph_intervention_reproduces_both_channels_and_the_orphan():
    import json

    from devtools.benchlab.graph_arms_study import FOLDER, replay

    observed = json.loads(json.dumps(replay()))
    saved = json.loads((FOLDER / 'results.json').read_bytes())
    for key in (
        'schema',
        'graph_sha256',
        'walk_sha256',
        'volume_sha256',
        'protocol_sha256',
    ):
        assert observed[key] == saved[key]
    assert observed['cases'].keys() == saved['cases'].keys()
    for name, case in observed['cases'].items():
        frozen = saved['cases'][name]
        assert {k: v for k, v in case.items() if k != 'runs'} == {
            k: v for k, v in frozen.items() if k != 'runs'
        }
        assert case['runs'].keys() == frozen['runs'].keys() == {'0', '3', '6'}
        for k, run in case['runs'].items():
            prior = frozen['runs'][k]
            assert (
                max(run['max_elimination_error'], prior['max_elimination_error'])
                < 1e-10
            )
            assert run['regions'].keys() == prior['regions'].keys()
            for v, row in run['regions'].items():
                assert row['hops'] == prior['regions'][v]['hops']
                assert row['first_exit'] == pytest.approx(
                    prior['regions'][v]['first_exit'], abs=1e-11, rel=0
                )
    y = observed['cases']['branched_tube_y']
    assert y['bands']['minimum_regions'] == [55] and y['bands']['first_threshold'] == 8
    (cut,) = y['bands']['separators']
    assert len(cut['regions']) == 31 and cut['diameter_hops'] == 10
    assert y['evaluation'] == [
        dict(
            contains_origin=True,
            distal_in_own_arm=dict(east=True, west=True, north=True),
        )
    ]
    assert [
        c
        for i, c in enumerate(cut['residual'])
        if i not in cut['mouth_to_residual'].values()
    ] == [[8]]
    bend = observed['cases']['curved_tube_120']
    assert (
        bend['bands']['status'] == 'two_terminals' and not bend['bands']['separators']
    )
