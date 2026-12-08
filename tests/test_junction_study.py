"""Check finite-graph junction inference against held-out synthetic controls."""

from fractions import Fraction as F

import pytest

from devtools.benchlab.junction_graph import measure_component


def _graph(edges, coordinates, mouths):
    nodes = [
        dict(id=i, witness_nm=[str(F(x)) for x in p], tetrahedron_id=i)
        for i, p in coordinates.items()
    ]
    patches = [
        dict(id=i, region_ids=list(pair), on_hull=False) for i, pair in enumerate(edges)
    ]
    openings = []
    for oid, region in mouths.items():
        pid = len(patches)
        patches.append(dict(id=pid, region_ids=[region], on_hull=True))
        openings.append(dict(id=oid, component_id=1, patch_ids=[pid]))
    return dict(
        nodes=nodes,
        patches=patches,
        seams=[],
        openings=openings,
        components=[dict(id=1, region_ids=list(coordinates), opening_ids=list(mouths))],
    )


def test_unequal_arms_meet_at_the_median_and_preserve_the_long_arm():
    xyz = {
        0: (0, 0, 0),
        1: (-1, 0, 0),
        2: (1, 0, 0),
        3: (2, 0, 0),
        4: (0, 1, 0),
        5: (0, 2, 0),
        6: (0, 3, 0),
    }
    graph = _graph(
        [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5), (5, 6)], xyz, {1: 1, 2: 3, 3: 6}
    )
    row = measure_component(graph, 1, [(F(1, 2), F(1))])
    assert row['optimal_region_ids'] == [0]
    assert row['center_nm'] == ['0'] * 3
    assert row['per_opening']['3']['depth']['0'] == 3
    assert row['bands'][0]['terminal_arms'] == 3
    assert row['bands'][0]['destinations'] == [[1], [2], [3]]
    for records in ('nodes', 'patches', 'openings'):
        graph[records].reverse()
    assert measure_component(graph, 1, [(F(1, 2), F(1))]) == row


def test_a_seam_counts_as_a_hop_and_a_sealed_region_has_no_ocean_depth():
    graph = _graph([(0, 1)], {0: (0, 0, 0), 1: (1, 0, 0), 2: (2, 0, 0)}, {1: 0})
    graph['seams'] = [dict(id=0, region_ids=[1, 2], patch_ids=[3, 4])]
    graph['patches'] += [
        dict(id=i, region_ids=[v], on_hull=False) for i, v in ((3, 1), (4, 2))
    ]
    row = measure_component(graph, 1, [(F(1, 2), F(1))])
    assert row['nearest_depth'] == {'0': 0, '1': 1, '2': 2}
    assert any(e['seam_ids'] == [0] for e in row['per_opening']['1']['layer_edges'])
    graph['openings'] = []
    graph['components'][0]['opening_ids'] = []
    assert measure_component(graph, 1, [])['nearest_depth'] is None


def test_independent_geometry_and_held_out_arm_paths():
    import json

    from devtools.benchlab import junction_reference as reference

    saved = json.loads((reference.ARTIFACTS / 'reference.json').read_bytes())
    assert reference.reference_study() == saved
    assert saved['y_separation']['status'] == 'proved'
    assert saved['y_separation']['terminal_sectors'] == ['east', 'north', 'west']
    assert saved['bend']['free_segments'] == 10 and not saved['bend']['end_chord_free']


def test_depth_cuts_on_the_five_node_probe_control_and_a_flat_saddle():
    from devtools.benchlab.probe_radius_tree import five_node_control

    positions = five_node_control()['positions']
    xyz = {i: (i, 0, 0) for i, _ in enumerate(positions)}
    chain = _graph([(0, 1), (1, 2), (2, 3), (3, 4)], xyz, {11: 0, 12: 4})
    row = measure_component(chain, 1, [])
    assert list(row['nearest_depth'].values()) == [0, 1, 2, 1, 0]
    assert row['depth_tree'][0]['groups'][0]['region_ids'] == [2]
    # A two-node plateau joins two blind tips one hop from the single mouth.
    g = _graph(
        [(0, 1), (0, 2), (1, 2), (1, 3), (2, 4), (3, 5), (4, 6)],
        {i: (i, 0, 0) for i in range(7)},
        {1: 0},
    )
    row = measure_component(g, 1, [])
    cuts = {c['depth']: c['groups'] for c in row['depth_tree']}
    assert [x['region_ids'] for x in cuts[2]] == [[3, 5], [4, 6]]
    assert cuts[1][0]['plateaus'] == [[1, 2]]
    assert cuts[1][0]['higher_group_ids'] == [3, 4]


@pytest.mark.parametrize('backend', ['python', 'rust'])
def test_native_study_matches_the_recorded_outcome(backend):
    import json

    from devtools.benchlab.junction_reference import ARTIFACTS
    from devtools.benchlab.junction_study import observe
    from topomt import get_attribution
    from topomt.dfnd import available_dfnd_backends

    if backend not in available_dfnd_backends():
        pytest.skip(f'{backend} backend unavailable')
    saved = json.loads((ARTIFACTS / 'observations.json').read_bytes())
    for case, expected in saved['cases'].items():
        actual = observe(case, backend=backend)
        assert (
            get_attribution(actual)['status']
            == get_attribution(expected)['status']
            == 'recorded'
        )
        assert actual['graph'] == expected['graph']
        assert actual['evaluation'] == expected['evaluation']
        assert actual['model_sha256'] == expected['model_sha256']


def test_frozen_hop_estimate_misses_the_y_and_preserves_the_bend():
    """Keep the v1 counterexample visible when a later estimator is compared."""
    import json
    from hashlib import sha256

    from devtools.benchlab.junction_reference import (
        ARTIFACTS,
        BEND,
        PROTOCOL_SHA,
        Y,
        input_profile,
    )
    from devtools.reference_validator.model import point
    from devtools.reference_validator.verify.geometry import point_is_free

    observed = json.loads((ARTIFACTS / 'observations.json').read_bytes())
    assert (
        observed['reference_sha256']
        == sha256((ARTIFACTS / 'reference.json').read_bytes()).hexdigest()
    )
    assert observed['protocol_sha256'] == PROTOCOL_SHA
    e = observed['cases'][Y]['evaluation']
    assert e['status'] == 'outside_protocol'
    assert e['criteria']['center_fits'] and e['criteria']['terminal_arms_at_both_bands']
    assert (
        e['criteria']['distinct_held_out_terminals']
        and not e['criteria']['location_within_tolerance']
    )
    assert F('0.444') ** 2 < F(e['center_error_squared_nm2']) < F('0.445') ** 2
    assert {k for k, v in e['arms'].items() if v['matches_distal_arm']} == {'east'}
    cover = e['separation']['cover']
    assert cover['status'] == 'free_separator_point' and cover['sheet'] == 'east_north'
    p = point(list(map(F, cover['point_nm'])))
    center = point(list(map(F, e['center']['point_nm'])))
    assert p[0] == p[1] > 0 and max(
        abs(x - y) for x, y in zip(p, center, strict=True)
    ) >= F(4, 10)
    assert point_is_free(input_profile(Y)[0], p)
    bend = observed['cases'][BEND]['evaluation']
    assert bend['status'] == 'within_protocol' and all(bend['criteria'].values())
