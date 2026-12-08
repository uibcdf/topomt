"""Independent section and original-graph checks for the broad blind-arm entrance."""

import gzip
import json

import pytest

from devtools.benchlab.wide_side_window import CASE, fixture, reference


def test_one_atom_widens_the_same_gate_and_two_restore_the_plug():
    from devtools.benchlab.side_arm_reference import fixture as narrow_fixture

    wide, _ = fixture('wide')
    closed, _ = fixture('plugged')
    narrow, _, _ = narrow_fixture('blind')
    assert {a for a in wide.atoms} < set(narrow.atoms) < set(closed.atoms)
    assert [len(m.atoms) for m in (wide, narrow, closed)] == [135, 136, 137]
    assert wide.probe == narrow.probe == closed.probe
    assert wide.domain == narrow.domain == closed.domain
    with pytest.raises(ValueError):
        fixture('other')


@pytest.mark.parametrize('state,counts', [('wide', (1, 1)), ('plugged', (2, 0))])
def test_independent_full_hull_and_complete_section(state, counts):
    actual = reference(state)
    saved = json.loads((CASE / 'reference_v1.json').read_bytes())[state]
    assert actual == saved
    assert (actual['regions'], actual['window_count']) == counts
    assert actual['openings'] == 2 and actual['upper_regions'] == 1
    assert actual['upper_hull_covered'] and actual['connected']['west_east']
    assert actual['locations']['distal']['point_state'] == 'free'
    assert actual['connected']['distal_west'] == (state == 'wide')
    assert actual['connected']['distal_east'] == (state == 'wide')
    assert all(v == (state == 'wide') for v in actual['free_segments'].values())
    assert actual['section_certificate_sha256'] != actual['topology_certificate_sha256']
    patches = {p['boundary_patch_id'] for p in actual['window_centers'].values()}
    assert len(patches) == 1 and (None in patches) == (state == 'plugged')


def test_public_sweep_and_held_out_routes_replay():
    from devtools.benchlab.wide_side_window_study import observe
    from topomt.dfnd import available_dfnd_backends

    saved = json.loads(gzip.decompress((CASE / 'observations_v1.json.gz').read_bytes()))
    for backend in available_dfnd_backends():
        for state in ('wide', 'plugged'):
            result = observe(state, backend=backend)
            assert all(result['agreement'].values())
            prior = saved[state][backend]
            for profile in (result, prior):
                for component in profile['components']:
                    for payload in ('scientific_attribution', 'source_attribution'):
                        assert component['tree'].pop(payload)['references']
            for key in (
                'public_features',
                'components',
                'routes',
                'anchors',
                'connected',
            ):
                assert json.loads(json.dumps(result[key])) == saved[state][backend][key]
            assert result['public_features']['channel'] == 1
            assert result['public_features']['mouth'] == 2
            assert result['public_features'].get('void', 0) == int(state == 'plugged')
            routes = result['routes']
            if state == 'wide':
                assert len(routes) == 2
                assert set(routes[0]['region_ids']).isdisjoint(routes[1]['region_ids'])
                (channel,) = result['components']
                assert (
                    len(channel['simple_transit_region_ids'])
                    == len(channel['region_ids'])
                    == 63
                )
                assert len(result['distal_membership']['simple_transit']) == 4
                assert channel['distal_groups'][0]['depth'] == 13
                first = next(g for g in channel['distal_groups'] if g['trunk_points'])
                assert (first['depth'], first['event']) == (9, 'grow')
            else:
                assert not routes
