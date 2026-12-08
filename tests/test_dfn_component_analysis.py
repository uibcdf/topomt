"""Scientific controls for the public component analysis entry point."""

import json
import math
from collections import Counter

import pytest

from topomt.dfnd import analyze_component


@pytest.fixture(scope='module')
def channel():
    from devtools.benchlab.catalog_topology import run

    topo = run('branched_tube_y', 2.4)
    (feature,) = topo.get_features(by='type', value='channel')
    return topo, feature


def test_original_depths_and_absorption_match_the_existing_public_channel_query(
    channel,
):
    topo, feature = channel
    a = analyze_component(topo, feature.feature_id)
    profile = topo.get_channel_mouth_profile(feature.feature_id)
    tree = topo.dfnd.analyze_component(profile['component_id']).bottom_up()
    exits = a.first_passage()
    registered = next(
        c
        for c in topo.dfnd.dfn.components.values()
        if c.component_key == tree['component_key']
    )
    assert (
        topo.dfnd.analyze_component(registered.component_id).region_ids == a.region_ids
    )
    assert analyze_component(topo.dfnd, registered).mouth_ids == a.mouth_ids
    assert tree['result_key'] == profile['result_key'] == exits['result_key']
    assert sorted(tree['region_order']) == sorted(profile['regions'])
    assert (
        sum(g['event'] == 'birth' for row in tree['levels'] for g in row['groups']) == 6
    )
    for rid, r in profile['regions'].items():
        assert tree['depths'][rid] == min(
            m['distance_hops'] for m in r['mouths'].values()
        )
        for name, mid in profile['mouths'].items():
            assert exits['mouths'][mid][rid]['first_exit_probability'] == pytest.approx(
                r['mouths'][name]['first_exit_probability']
            )
    with pytest.raises((ValueError, KeyError)):
        analyze_component(topo, 99999)


def test_walk_ensemble_budget_direction_and_profile(channel):
    topo, feature = channel
    a = analyze_component(topo, feature.feature_id)
    entry, target = a.mouth_ids[:2]
    normal = a.random_walk(entry_mouth=entry, n_walkers=200, seed=42, max_steps=10000)
    rerun = a.random_walk(entry_mouth=entry, n_walkers=200, seed=42, max_steps=10000)
    assert (
        normal['exit_counts'] == rerun['exit_counts']
        and normal['visits'] == rerun['visits']
    )
    assert (
        sum(normal['exit_counts'].values()) == 200
        and normal['censored'] == normal['trapped'] == 0
    )
    assert sum(a.occupation_profile(normal)['probabilities'].values()) == pytest.approx(
        1
    )
    limited = a.random_walk(entry_mouth=entry, n_walkers=5, seed=1, max_steps=0)
    assert limited['censored'] == 5 and limited['trapped'] == 0
    for direction, mouth, source in [
        ('uphill', entry, entry),
        ('downhill', target, entry),
    ]:
        record = a.fugitive_walk(
            mouth,
            direction=direction,
            entry_mouth=source,
            n_walkers=60,
            seed=7,
            prune_traps=direction == 'uphill',
            keep_paths=True,
        )
        assert sum(record['exit_counts'].values()) == 60
        for path in record['paths']:
            levels = [record['distances'][v] for v in path['regions']]
            assert levels == sorted(levels, reverse=direction == 'downhill')
            assert path['exit'] != entry


def test_configurational_and_path_ensemble_models_have_distinct_inputs(channel):
    from devtools.benchlab.catalog_topology import run

    topo = run('curved_tube_120', 1.4)
    (f,) = topo.get_features(by='type', value='channel')
    a = analyze_component(topo, f.feature_id)
    weights = {v: 1 for v in a.region_ids}
    reference, rare = a.region_ids[:2]
    weights[reference] = 2
    free = a.equilibrium_profile(weights, reference_region=reference)
    assert free['delta_f_over_kbt'][rare] == pytest.approx(math.log(2))
    prior = a.random_walk(
        start_region=a.region_ids[len(a.region_ids) // 2], n_walkers=300, seed=19
    )
    m, n = a.mouth_ids
    assert min(prior['exit_counts'].values()) > 0
    result = a.maximum_caliber(prior, target={m: 0.25, n: 0.75})
    for k, p in [(m, 0.25), (n, 0.75)]:
        assert p == pytest.approx(
            result['path_multipliers'][k] * prior['exit_counts'][k] / 300
        )
        hist = prior['exit_lengths_hops'][k]
        assert result['conditional_mean_hops'][k] == pytest.approx(
            sum(h * t for h, t in hist.items()) / sum(hist.values())
        )
    reloaded = json.loads(json.dumps(prior))
    assert (
        a.maximum_caliber(reloaded, target={m: 0.25, n: 0.75})['posterior_mean_hops']
        == result['posterior_mean_hops']
    )
    one = a.random_walk(entry_mouth=m, n_walkers=1, seed=3)
    with pytest.raises(ValueError, match='zero prior support'):
        a.maximum_caliber(one, target={m: 0.5, n: 0.5})
    assert 'doi:10.1103/RevModPhys.85.1115' in {
        item['item']['id'] for item in result['scientific_attribution']['references']
    }
    with pytest.raises(ValueError):
        a.maximum_caliber(prior, target={m: 0.25, n: 0.15})
    with pytest.raises(ValueError):
        analyze_component(channel[0], channel[1].feature_id).occupation_profile(prior)


def test_parallel_crossings_absorb_in_their_observed_ratio_and_classify_a_trap():
    from topomt.dfnd._component_walks import sample

    kw = dict(
        start=0,
        entry=None,
        target=None,
        direction='ordinary',
        prune=False,
        n_walkers=4000,
        seed=21,
        max_steps=4,
        keep_paths=False,
    )
    walk = sample({0: Counter()}, {2: Counter({0: 1}), 3: Counter({0: 3})}, **kw)
    assert walk['exit_counts'][2] / 4000 == pytest.approx(0.25, abs=0.025)
    assert walk['exit_lengths_hops'][2] == {0: walk['exit_counts'][2]}
    assert walk['visits'] == walk['walkers_visiting'] == {0: 4000}
    # A connected equal-depth loop without an onward path is a genuine
    # directed trap, even though a local walker always has a neighbor.
    graph = {
        0: Counter({1: 1, 2: 1, 3: 1}),
        1: Counter({0: 1, 2: 1}),
        2: Counter({0: 1, 1: 1}),
        3: Counter({0: 1}),
    }
    mouths = {2: Counter({0: 1}), 3: Counter({3: 1})}
    kw.update(start=1, target=2, direction='uphill', n_walkers=7)
    walk = sample(graph, mouths, **kw)
    assert walk['unreachable_region_ids'] == [1, 2]
    assert walk['trapped'] == 7 and walk['censored'] == 0
    with pytest.raises(ValueError, match='survives'):
        sample(graph, mouths, **{**kw, 'prune': True})


def test_enclosed_wet_component_and_missing_native_source():
    from devtools.benchlab.probe_access_volumes import native_data
    from devtools.benchlab.wide_side_window import fixture
    from topomt.topography.Topography import Topography

    data = native_data(fixture('plugged')[0])
    a = data.analyze_component(2)
    assert not a.mouth_ids and a.bottom_up()['status'] == 'enclosed'
    assert a.equilibrium_profile(dict.fromkeys(a.region_ids, 1))['probabilities'][
        a.region_ids[0]
    ] == pytest.approx(1 / len(a.region_ids))
    with pytest.raises(ValueError, match='enclosed'):
        a.first_passage()
    with pytest.raises(ValueError, match='enclosed'):
        a.random_walk(start_region=a.region_ids[0])
    with pytest.raises(ValueError, match='shared_faces'):
        analyze_component(Topography(), 1)


def test_analysis_credit_distinguishes_selection_reuse_and_executed_solves(channel):
    ackredit = pytest.importorskip('ackredit')
    topo, feature = channel
    with ackredit.session('public component analysis selection'):
        a = analyze_component(topo, feature.feature_id)
        assert not ackredit.get_attribution().to_dict()['items']
        tree = a.bottom_up()
    assert tree['source_attribution']['references']
    assert {
        r['context']['method'] for r in tree['scientific_attribution']['references']
    } == {'component_analysis'}
    exact = a.first_passage()
    assert {'numpy', 'scipy'} <= {
        r['context']['method'] for r in exact['scientific_attribution']['references']
    }
