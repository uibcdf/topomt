"""Verify paths that return across the first section before absorption."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import fixed_sections as study
from devtools.reference_validator.verify._interval import _exact, _Interval


def chain():
    edges: dict[int, dict] = {i: {} for i in range(5)}
    for i in range(4):
        edges[i][i + 1] = edges[i + 1][i] = _exact(1)
    return edges


def test_symmetric_returns_cancel_without_disappearing():
    # Absorb across 1--2 or 2--3, or continue to 0 and 4.
    row = study.coupled(chain(), {}, {0, 1}, {3, 4}, {0}, {4})[2]
    assert row['near'] == row['center'] == _exact(F(1, 2))
    assert row['near_center'] == row['far_outer'] == _exact(F(3, 8))
    assert row['near_outer'] == row['far_center'] == _exact(F(1, 8))
    assert row['ocean'] == _exact(0)


def test_absorb_on_far_plane_and_keep_competing_ocean_escape():
    row = study.coupled(chain(), {1: _exact(1)}, {0, 1}, {3, 4}, {0}, {3})[2]
    assert row['near'] == row['far'] == _exact(F(1, 2))
    assert row['far_outer'] == row['far']
    assert row['far_center'] == _exact(0)
    assert (
        row['near_center']
        == row['near_ocean']
        == row['near_outer'] * _exact(2)
        == _exact(F(1, 5))
    )
    assert row['ocean'] == row['near_ocean']


def test_interval_weights_do_not_decide_a_tie():
    edges = chain()
    edges[2][3] = edges[3][2] = _Interval(F(1), F(2))
    row = study.coupled(edges, {}, {0, 1}, {3, 4}, {0}, {4})[2]
    assert row['near'].lower <= F(1, 3) < F(1, 2) <= row['near'].upper
    avg = study.summarize({2: row}, {2: _exact(1)})
    assert avg['preference'] == 'unresolved'


def test_reject_bypass_direct_escape_wrong_target_or_separate_bands():
    edges = chain()
    with pytest.raises(ValueError, match='hull'):
        study.coupled(edges, {2: _exact(1)}, {0, 1}, {3, 4}, {0}, {4})
    with pytest.raises(ValueError, match='target'):
        study.coupled(edges, {}, {0, 1}, {3, 4}, {0, 2}, {4})
    edges[1][3] = edges[3][1] = _exact(1)
    with pytest.raises(ValueError, match='bypass'):
        study.coupled(edges, {}, {0, 1}, {3, 4}, {0}, {4})
    edges = chain()
    edges[5] = {}
    with pytest.raises(ValueError, match='connected'):
        study.coupled(edges, {}, {0, 1}, {3, 4}, {0}, {4})


def test_split_carrier_on_one_side_and_straddling_rejection():
    cells = [dict(region_ids=[1, 2], atom_indices=[0, 1, 2, 3])]
    x = [F(0), F(0), F(1, 4), F(1, 4)]
    assert study.sides(cells, x) == ({1, 2}, set(), set())
    x[1] = F(3, 8)
    with pytest.raises(ValueError, match='straddle'):
        study.sides(cells, x)
    with pytest.raises(ValueError, match='repeated'):
        study.sides(cells * 2, [F(0), F(0), F(1, 4), F(1, 4)])


def test_both_preparations_and_the_open_control_retain_the_mesh_reversal():
    with gzip.open(study.CASE / 'fixed_sections_v1.json.gz') as stream:
        cases = json.load(stream)['cases']
    for law in ('uniform', 'volume', 'open'):
        for name, case in cases.items():
            east, north = (
                case['arms'][arm]['area']['averages'][law] for arm in ('east', 'north')
            )
            assert north['preference'] == 'inward'
            assert east['preference'] == (
                'outward' if name == 'east_inner' else 'inward'
            )
            assert (F(east['center'][1]) < F(1, 2)) == (name == 'north_inner')
            for row in (east, north):
                toward = (
                    study._interval(row['near'])
                    - study._interval(row['near_outer'])
                    + study._interval(row['far_center'])
                )
                assert study.agree(toward, study._interval(row['center']))


def test_live_replay_of_both_arm_profiles():
    raw = (study.CASE / 'fixed_sections_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == 'b9e2cd60ceafeaa7dd16f767df1c23c543520122e2f2ae9da972ecff25dcd06d'
    )
    saved = json.loads(gzip.decompress(raw))
    current = json.loads(json.dumps(study.run()))
    assert set(current['cases']) == set(study.check.results()['cases'])
    for data in (current, saved):
        for mesh in data['cases'].values():
            assert mesh.pop('scientific_attribution')['references']
            for arm in mesh['arms'].values():
                for kernel in ('count', 'area'):
                    for law in ('uniform', 'volume', 'open'):
                        row = arm[kernel]['averages'][law]
                        assert row['ocean'] == ['0', '0']
                        for event in ('center', 'near', 'far_center', 'near_outer'):
                            lo, hi = map(F, row[event])
                            assert 0 <= lo <= hi <= 1 and hi - lo < F(1, 10**8)
    assert current == saved
