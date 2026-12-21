"""Check route turn selection and physical stationing for the finite study."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.turning_routes import choose_junction, station
from devtools.reference_validator.model import point

SYNTHETIC = Path(__file__).parents[1] / 'docs/content/benchlab/synthetic'


def test_three_branches_with_an_extra_turn_meet_at_the_same_center():
    graph = {
        0: [(2, 4)],
        1: [(4, 3)],
        2: [(0, 4), (4, 2)],
        3: [(4, 5)],
        4: [(1, 3), (2, 2), (3, 5)],
    }
    result = choose_junction(graph, [0, 1, 3])
    assert list(result['centers']) == [4]
    assert result['centers'][4] == {0: [4, 2, 0], 1: [4, 1], 3: [4, 3]}
    assert result['maximum_detour'] == 0


def test_a_short_route_through_another_mouth_is_not_a_valid_interior_branch():
    graph = {
        0: [(3, 1)],
        1: [(3, 1), (4, 1)],
        2: [(4, 1)],
        3: [(0, 1), (1, 1)],
        4: [(1, 1), (2, 1)],
    }
    assert choose_junction(graph, [0, 1, 2])['status'] == 'insufficient_routes'


def test_section_normal_turns_with_the_route():
    path = [point(r) for r in ((0, 0, 0), (1, 0, 0), (1, 2, 0))]
    assert station(path, F(3, 2)) == (point((1, F(1, 2), 0)), point((0, 2, 0)))
    assert station(path, F(1)) == (point((1, 0, 0)), point((0, 2, 0)))
    assert station(path, F(3)) is None


def _received(path):
    return json.loads(gzip.decompress(path.read_bytes()))['results']


def test_lattice_qualification_keeps_incidence_and_extent_separate():
    directory = SYNTHETIC / 'unequal_arm_junction'
    cases = {
        'west': (1, 4),
        'north': (3, 4),
        'west_larger': (1, 2),
    }
    for name, (curved_opening, distinct_extents) in cases.items():
        path = directory / f'turning_routes_{name}_v1.json.gz'
        result = _received(path)
        assert set(result['localization']) == {'3-1', '6-1'}
        for row in result['localization'].values():
            assert row['meets_location_budget']
            assert curved_opening in row['obstructed_endpoint_chords']
        partitions = result['partitions']
        assert len(partitions['fresh_gate']['extents']) == distinct_extents
        assert all(
            row['contains_reference']
            for rows in partitions['admitted_center_checks'].values()
            for row in rows
        )

    west = directory / 'turning_routes_west_v1.json.gz'
    larger = _received(directory / 'turning_routes_west_larger_v1.json.gz')
    assert larger['fixed_source_sha256'] == sha256(west.read_bytes()).hexdigest()
    assert {
        n: row['status']
        for n, row in larger['partitions']['fixed_gate']['candidates'].items()
    } == {
        'fixed/3-1/far': 'unavailable',
        'fixed/3-1/near': 'admitted',
        'fixed/6-1/far': 'unavailable',
        'fixed/6-1/near': 'admitted',
    }
    differences = larger['fixed_section_volume_change_nm3']
    assert set(differences) == {'3-1/near', '6-1/near'}
    assert all(F(row['decrease'][0]) > 0 for row in differences.values())


def test_controls_keep_the_y_location_miss_and_the_two_mouth_abstention():
    y = _received(SYNTHETIC / 'branched_tube_y/turning_routes_v1.json.gz')
    assert set(y['localization']) == {'3-1', '6-1'}
    assert not any(row['meets_location_budget'] for row in y['localization'].values())

    bend = _received(SYNTHETIC / 'matched_lattice_bend/turning_routes_v1.json.gz')
    assert bend['prediction']['status'] == 'requires_three_openings'
    assert len(bend['prediction']['opening_ids']) == 2
    assert bend['localization'] == {}
