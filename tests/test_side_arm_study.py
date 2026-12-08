"""Replay the matched DFNs and keep blind detection separate from outlet counts."""

import gzip
import json

import pytest

from devtools.benchlab.side_arm_reference import BLIND, REJOINED, STATES
from devtools.benchlab.side_arm_study import observe, simple_transit
from topomt.dfnd import available_dfnd_backends


def test_simple_transit_can_choose_a_return_corridor_but_omits_a_single_attachment():
    adj = {0: {1}, 1: {0, 2, 3, 4}, 2: {1, 3, 5}, 3: {1, 2}, 4: {1}, 5: {2}}
    assert simple_transit(adj, {1: {0}, 2: {5}}) == {0, 1, 2, 3, 5}
    assert simple_transit({0: {1}, 1: {0}}, {1: {0}, 2: {0}}) == {0}


def test_fresh_graph_measurement_credits_networkx_but_reading_saved_profiles_is_quiet():
    ackredit = pytest.importorskip('ackredit')
    with ackredit.session('side-arm transit'):
        result = observe('blind', backend='python')
        assert result['scientific_attribution']['status'] == 'recorded'
        assert 'networkx:article:2008' in {
            item['id'] for item in ackredit.get_attribution().to_dict()['items']
        }
    with ackredit.session('side-arm reader'):
        saved = json.loads(
            gzip.decompress((BLIND / 'blind_dfnd_v1.json.gz').read_bytes())
        )
        assert saved['blind']['python']['connected'] == result['connected']
        assert not ackredit.get_attribution().to_dict()['items']


@pytest.mark.parametrize('state', STATES)
@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_native_profile_agrees_with_checked_independent_anchors_and_public_ownership(
    state, backend
):
    observed = observe(state, backend=backend)
    folder = REJOINED if state.startswith('rejoined') else BLIND
    prefix = 'rejoined' if state.startswith('rejoined') else 'blind'
    records = json.loads(
        gzip.decompress((folder / f'{prefix}_dfnd_v1.json.gz').read_bytes())
    )
    saved = records[state][backend]
    assert (
        observed['source_attribution']['references']
        and saved['source_attribution']['references']
    )
    for run in (observed, saved):
        assert 'networkx:article:2008' in {
            item['item']['id'] for item in run['scientific_attribution']['references']
        }
    fields = set(saved) - {'source_attribution', 'scientific_attribution'}
    assert fields == set(observed) - {'source_attribution', 'scientific_attribution'}
    assert {k: json.loads(json.dumps(observed[k])) for k in fields} == {
        k: saved[k] for k in fields
    }
    assert all(observed['agreement'].values())
    assert observed['connected']['distal_west'] == (state != 'blind_left_blocked')
    assert (
        observed['public_features'].get('channel') == 1
        and observed['public_features'].get('mouth') == 2
    )
    assert observed['public_features'].get('void', 0) == int(
        state == 'blind_left_blocked'
    )
    (channel,) = (c for c in observed['components'] if c['mouths'])
    assert channel['degree_three_choices'] == []
    assert channel['extent_status'] == 'requires_at_least_three_mouths'
    distal = observed['distal_membership']
    assert distal['incident_regions'] and not any(distal['uphill'].values())
    assert set(distal['simple_transit']) == (
        set(distal['incident_regions']) if state == 'rejoined' else set()
    )
    off_route = channel['off_transit_pieces']
    if state in ('blind', 'rejoined_left_blocked'):
        (piece,) = off_route
        assert set(piece['region_ids']) >= set(distal['incident_regions'])
        (attachment,) = piece['transit_neighbors']
        root = 'left_root' if state == 'blind' else 'right_root'
        assert attachment in observed['anchors'][root]['region_ids']
    else:
        assert not off_route
