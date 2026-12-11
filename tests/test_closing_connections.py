import json

import pytest

from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.closing_connection_evaluation import REFINED, evaluate
from devtools.benchlab.closing_connection_refinement import COARSE, _tighten, _touching
from devtools.benchlab.closing_connections import (
    UnresolvedSweep,
    _additions,
    _brackets,
    _cut_evidence,
    _radii,
)


def test_split_descendants_do_not_join_paths_in_the_open_projection():
    graph = dict(
        components=[dict(region_ids=[0, 1]), dict(region_ids=[2, 3])],
        patches=[dict(region_ids=[0, 1])],
        seams=[dict(region_ids=[2, 3])],
    )
    evidence = _cut_evidence(
        graph, {0: 8, 1: 100, 2: 8, 3: 101}, {8, 100, 101}, {100}, {101}
    )
    assert evidence['survives'] == {8, 100, 101}
    assert evidence['chamber'] == {8, 100}
    assert evidence['competing'] == {8, 101}
    assert evidence['edges'] == {(8, 100), (8, 101)}


def test_closure_brackets_withhold_reappearing_events():
    assert _brackets([(1, {2, 3}), (2, {3}), (3, {3})]) == {2: [1, 2], 3: [3, None]}
    with pytest.raises(UnresolvedSweep, match='reappeared'):
        _brackets([(1, {2}), (2, set()), (3, {2})])


def test_additions_require_separated_intervals():
    chamber = {1: [2, None], 2: [3, None], 3: [2, 3], 4: [4, 5]}
    competing = {1: [1, 2], 2: [1, 2], 3: [1, None], 4: [1, 2]}
    assert _additions([4], chamber, competing) == [2]


def test_probe_schedule_includes_the_exact_sealed_cut_between_grid_points():
    assert _radii(0.09375, 0.09521484375) == [0.09375, 0.0947265625, 0.09521484375]


def test_refinement_reuses_old_samples_and_checks_consistency():
    original = {1: [1, 2], 2: [2, None]}
    assert _tighten(original, [(1.5, {2})]) == {1: [1, 1.5], 2: [2, None]}
    with pytest.raises(UnresolvedSweep, match='contradicts'):
        _tighten(original, [(2.5, {1, 2})])


def test_touching_selector_visits_only_excluded_regions_with_adjacent_intervals():
    regions = {
        '1': {'chamber': [2, 3], 'competing': [1, 2]},
        '2': {'chamber': [2, 3], 'competing': [1, 2]},
        '3': {'chamber': [2, 3], 'competing': [2, 3]},
    }
    assert _touching(regions, [1]) == [2]


def test_closed_connection_midpoints_recover_the_measured_minima_on_both_offsets():
    coarse = _read('closing_connections_predictions_v1.json.gz', COARSE)
    refined = _read('closing_connections_refined_v1.json.gz', REFINED)
    scored = _read(
        'closing_connections_refined_scores_v1.json.gz',
        '3ea77f32bf69e81ddbe50185219e17395649cfe5b9d0961f29ecf6270fd1ed45',
    )
    assert json.loads(json.dumps(evaluate(refined=True))) == scored
    assert scored['transfer_passes']
    assert {
        name: row['added'] for name, row in refined['states'].items() if row['added']
    } == {
        'offset': [4],
        'held_out': [8],
    }
    assert all(not row['added'] for row in coarse['states'].values())
    for name, region in [('offset', 4), ('held_out', 8)]:
        old = coarse['states'][name]['regions'][str(region)]
        new = refined['states'][name]['regions'][str(region)]
        assert old['chamber'][0] == old['competing'][1]
        assert new['chamber'][0] > new['competing'][1]
        assert scored['states'][name]['added_locations'][str(region)] == 'central'
        assert scored['states'][name]['outcome'] == 'reduced'
    assert all(row['connected'] for row in scored['states'].values())


def test_saved_shared_endpoints_agree_with_the_independent_hull_components():
    reference = _read(
        'closing_connections_reference_v1.json.gz',
        'a7db20291433eca9334ddb4dbb92d5bf530cdb2e8423ea8542b1a65c83bbb57e',
    )
    assert reference['refined_sha256'] == REFINED
    assert reference['coarse_sha256'] == COARSE
    assert set(reference['states']) == {'offset', 'held_out'}
    for state, region in [('offset', '4'), ('held_out', '8')]:
        (row,) = reference['states'][state]
        assert row['status'] == 'checked'
        assert row['cut']['probe_nm'] == 0.1259765625
        assert row['receiving']['all_components_match']
        target = row['targets'][region]
        assert target['agrees']
        assert target['component_ids'] == target['chamber_ids']
        assert target['chamber_ids'] and not target['competitor_ids']
