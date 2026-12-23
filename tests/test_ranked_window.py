"""Check a conservative window ranking and its reserved geometry."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.ranked_window import (
    PROTOCOL,
    PROTOCOL_PATH,
    reserved_arm,
    select_by_area,
)


def station(x, status, lo, hi):
    return dict(position_nm=x, status=status, area_nm2=[str(lo), str(hi)])


def test_ranking_selects_a_supported_section_with_strict_area_separation():
    downstream = station('1', 'excluded', 1, 2)
    interior = station('1/2', 'supported', 8, 9)
    window = station('3/4', 'supported', 4, 5)
    decision = select_by_area([interior, window, downstream])
    assert decision == dict(
        status='selected', selected_nm='3/4', possible_nm=['1/2', '3/4']
    )


def test_ranking_preserves_uncertainty_for_a_tie_or_unresolved_competitor():
    window = station('3/4', 'supported', 4, 5)
    for competing in (
        station('1/2', 'supported', 5, 6),
        station('1/2', 'unresolved', 1, 2),
    ):
        assert select_by_area([competing, window])['selected_nm'] is None
    assert (
        select_by_area([station('1/2', 'unresolved', 1, 2)])['status'] == 'unresolved'
    )
    assert select_by_area([station('1/2', 'excluded', 1, 2)])['status'] == (
        'no_supported_boundary'
    )


def test_reserved_arm_has_distinct_interior_window_and_distal_radii():
    source, paths = reserved_arm()
    assert source.probe == F(3, 32)
    assert paths['turned'][1:] == [(F(5, 4), F(0), F(0)), (F(5, 4), F(1, 2), F(0))]
    radii = {atom.center: atom.radius for atom in source.atoms}
    assert [radii[(x, F(1, 4), F(0))] for x in (F(1, 4), F(1, 2), F(3, 4), F(1))] == [
        F(1, 16),
        F(3, 32),
        F(1, 8),
        F(19, 128),
    ]


def test_frozen_ranking_selects_the_window_and_abstains_on_the_uniform_tube():
    payload = (
        PROTOCOL_PATH.parent / 'ranked_window_predictions_v1.json.gz'
    ).read_bytes()
    assert sha256(payload).hexdigest() == (
        '82fcdb76ef8543ecd1280ab1b7b303cef433b43a2e32b8444deaa27788d0fdb7'
    )
    data = json.loads(gzip.decompress(payload))
    assert data['protocol_sha256'] == PROTOCOL
    case, tube = (data['cases'][name] for name in ('extended_arm', 'uniform_tube'))
    assert case['source_sha256'] == reserved_arm()[0].digest
    assert case['minimum_area_nm'] == ['1']
    assert case['area_rank'] == dict(
        status='selected', selected_nm='3/4', possible_nm=['1/4', '1/2', '3/4']
    )
    assert tube['area_rank']['selected_nm'] is None


def test_checked_public_cuts_preserve_mouths_and_verify_the_selected_volume():
    payload = (PROTOCOL_PATH.parent / 'ranked_window_checks_v1.json.gz').read_bytes()
    assert sha256(payload).hexdigest() == (
        '69550eda1da267652c6f2645f6c3bae90bda9e3be41ee1705979b6d685941d3f'
    )
    data = json.loads(gzip.decompress(payload))
    predictions = (
        PROTOCOL_PATH.parent / 'ranked_window_predictions_v1.json.gz'
    ).read_bytes()
    assert data['prediction_sha256'] == sha256(predictions).hexdigest()
    assert data['backends'] == ['python', 'rust']
    assert data['meets_panel_criterion']
    assert all(data['routes_free'].values())
    assert not data['chord_free']
    former, collar, selected, distal = data['candidates']
    assert selected['east_plane_nm'] == data['ranked']['selected_nm'] == '3/4'
    assert selected['missed_nm3'] == selected['excess_nm3'] == ['0', '0']
    assert F(former['missed_nm3'][0]) > F(15, 1000)
    assert F(collar['missed_nm3'][0]) > F(4, 1000)
    assert F(distal['excess_nm3'][0]) > F(1, 1000)
    for candidate in data['candidates']:
        assert candidate['checked_topology']['surviving_components'] == 5
        assert sorted(x[0] for x in candidate['part_openings'] if x) == [1, 2, 3, 4]
