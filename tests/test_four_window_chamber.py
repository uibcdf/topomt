import gzip
import json
from fractions import Fraction

from devtools.benchlab import four_window_chamber_reference as ref


def test_saved_native_receiving_keeps_degree_and_central_extent_separate():
    saved = json.loads(gzip.decompress((ref.CASE / 'dfnd_v1.json.gz').read_bytes()))
    for state in ref.STATES:
        profiles = saved['profiles'][state]
        assert [p['python']['probe_nm'] for p in profiles] == ref.spec()[
            'probe_radii_nm'
        ]
        for pair in profiles:
            a, b = pair['python'], pair['rust']
            assert a['result_key'] == b['result_key']
            for k in (
                'agreement',
                'locations',
                'open_carrier_graph',
                'central_volumes_nm3',
                'bands',
                'public',
            ):
                assert a[k] == b[k]
            assert all(a['agreement'].values())
        first = profiles[0]['python']
        assert first['public'] == {'channel': 1, 'mouth': 4}
        graph = first['open_carrier_graph']
        assert graph == saved['profiles']['crossing'][0]['python']['open_carrier_graph']
        assert [len(graph[k]) for k in ('nodes', 'edges', 'mouths')] == [49, 64, 4]
        assert len(first['bands']) == 1
        band = first['bands'][0]
        assert band['width'] == 0
        for selection in band['selections'].values():
            assert selection['degrees'] == [4] and selection['zones'] == [
                [7, 15, 18, 39]
            ]
            (score,) = selection['scores']
            assert score['status'] == 'measured' and score['excess'] == ['0', '0']
            assert Fraction('0.80') < Fraction(score['coverage'][0]) < Fraction('0.85')
        endpoints = saved['extinction_checks'][state]
        for backend in ('python', 'rust'):
            assert [e[backend]['central_count'] for e in endpoints] == [
                e['reference_count'] for e in endpoints
            ]
            assert [e[backend]['central_count'] for e in endpoints] == [4, 0]
            assert all(
                e[backend]['witnesses_free'] and not e[backend]['straddling']
                for e in endpoints
            )


def test_live_graph_selects_the_band_before_scoring_the_open_chamber():
    from devtools.benchlab.four_window_chamber_study import observe

    stored = json.loads(gzip.decompress((ref.CASE / 'dfnd_v1.json.gz').read_bytes()))
    expected = stored['profiles']['chamber'][0]['python']
    actual = observe('chamber', 0.09375, backend='python')
    assert (
        actual['open_carrier_graph']['sha256']
        == expected['open_carrier_graph']['sha256']
    )
    for field in ('result_key', 'public', 'bands', 'central_volumes_nm3', 'agreement'):
        assert actual[field] == expected[field]
