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
