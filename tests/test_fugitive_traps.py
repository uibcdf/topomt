"""Distinguish a closed plateau, its feeders and a possible loss of escape."""

import json
from collections import Counter
from fractions import Fraction

from devtools.benchlab.fugitive_traps import analyze_traps, replay
from devtools.benchlab.fugitive_walk import FOLDER


def test_two_entrances_to_a_trap_and_an_escape_vote_at_the_same_region():
    # Entry 0 has a successful branch to 1 and a forced-failure feeder at 2.
    # Plateau 3--4 is closed. Region 1 has two terminal votes.
    run = analyze_traps(
        [(0, 1), (0, 2), (2, 3), (2, 4), (3, 4)],
        [(0, 10), (1, 11), (1, 12)],
        10,
        count=1000,
        seed=7,
    )
    assert run['trap_cores'] == [[3, 4]] and run['forced_feeders'] == [2]
    assert run['mixed'] == [0] and run['escape_only'] == [1]
    assert run['inlet_probabilities'] == {
        'mouth_11': '1/4',
        'mouth_12': '1/4',
        'trap_3': '1/2',
    }
    assert run['failure_crossings'][0][:2] == [0, 2]
    assert {v: r['backsteps'] for v, r in run['escape_with_retreat'].items()} == {
        2: 1,
        3: 2,
        4: 2,
    }


def test_two_independent_closed_groups_and_direct_exit_at_the_entry():
    run = analyze_traps(
        [(0, 1), (0, 2), (1, 3), (0, 4)],
        [(0, 10), (0, 11), (3, 12)],
        10,
        count=0,
        seed=8,
    )
    assert run['trap_cores'] == [[2], [4]]
    assert run['inlet_probabilities'] == {
        'mouth_11': '1/4',
        'mouth_12': '1/4',
        'trap_2': '1/4',
        'trap_4': '1/4',
    }


def test_original_y_traps_and_different_entry_orientations_replay():
    result = replay()
    rotated = result['other_entries']
    assert set(rotated) == {2, 3}
    runs = [result, *rotated.values()]
    for run in runs:
        cores = {v for g in run['trap_cores'] for v in g}
        sets = [
            cores,
            set(run['forced_feeders']),
            set(run['mixed']),
            set(run['escape_only']),
        ]
        assert sum(map(len, sets)) == len(set.union(*sets)) == 85
        assert sum(run['observed'].values()) == 10_000
        assert set(run['outside_downhill_support']) == sets[0] | sets[1]
    assert result['trap_cores'] == [[15], [24], [36], [78, 79]]
    assert [len(result[k]) for k in ('forced_feeders', 'mixed', 'escape_only')] == [
        9,
        59,
        12,
    ]
    assert result['observed'] == dict(
        mouth_2=174, mouth_3=18, trap_15=1136, trap_24=223, trap_36=931, trap_78=7518
    )
    assert result['probabilities'][55]['mouth_3'] == '1/6'
    assert result['failure_crossings'][-2:] == [[76, 80, 5020], [77, 78, 2498]]
    shared_failure = set.intersection(
        *(set(r['outside_downhill_support']) for r in runs)
    )
    assert (
        shared_failure == set(result['outside_downhill_support'])
        and len(shared_failure) == 14
    )
    assert set.intersection(*(set().union(*r['trap_cores']) for r in runs)) == {79}
    assert Counter(w['backsteps'] for w in result['escape_with_retreat'].values()) == {
        1: 12,
        2: 2,
    }
    west, north = (
        Fraction(result['inlet_probabilities'][m]) for m in ('mouth_2', 'mouth_3')
    )
    assert north / (west + north) == Fraction(78, 733)
    assert json.loads(json.dumps(result)) == json.loads(
        (FOLDER / 'trap_results.json').read_bytes()
    )
