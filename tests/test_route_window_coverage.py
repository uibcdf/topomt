"""Check continuous interval logic independently of the DFND slab solver."""

import gzip
import json
from fractions import Fraction as F

from devtools.benchlab import local_exit_reference as local
from devtools.benchlab.route_window_coverage import _crossing, _partition


def test_inner_and_outer_slabs_bound_a_sliding_window():
    exit_at, h = F(2, 3), F(1, 4)

    def observe(station, bounds):
        assert bounds[0] < station < bounds[1]
        status = (
            'lateral_access' if bounds[0] <= exit_at <= bounds[1] else 'no_hull_access'
        )
        return dict(status=status)

    rows = list(_partition(observe, h, h))
    assert rows[0]['start'] == 0 and rows[-1]['end'] == 1
    assert all(a['end'] == b['start'] for a, b in zip(rows, rows[1:]))
    assert {row['status'] for row in rows} == {
        'confined',
        'lateral_access',
        'unresolved',
    }
    for row in rows:
        a, b = row['start'], row['end']
        if row['status'] == 'confined':
            assert b < exit_at - h or a > exit_at + h
        elif row['status'] == 'lateral_access':
            assert exit_at - h <= a < b <= exit_at + h
        else:
            assert b - a == F(1, 16)


def test_terminal_only_is_laterally_confined_but_mixed_roles_remain_unresolved():
    h = F(1, 2)
    for observed, expected, count in (
        ('terminal_only', 'confined', 2),
        ('unresolved', 'unresolved', 8),
    ):
        rows = list(_partition(lambda *_: dict(status=observed), h, h))
        assert len(rows) == count
        assert {row['status'] for row in rows} == {expected}
        assert rows[0]['outer']['status'] == observed


def test_crossing_samples_the_actual_through_route_and_covers_its_length():
    profile = _crossing('python')
    a, b = (F(p[0]) for p in profile['route_nm'])
    rows = profile['intervals']
    assert rows[0]['status'] == rows[-1]['status'] == 'confined'
    assert any(r['status'] == 'lateral_access' for r in rows)
    for row in rows:
        t = (F(row['start']) + F(row['end'])) / 2
        assert F(row['outer']['station_nm'][0]) == a + t * (b - a)
    assert sum(F(v[0]) for v in profile['lengths_nm'].values()) == b - a


def test_paired_lattice_receipt_preserves_openings_and_overlapping_transition_bounds():
    path = local.ARTIFACTS / 'paired_lattice_route_coverage_v1.json.gz'
    receipt = json.loads(gzip.decompress(path.read_bytes()))
    cases = receipt['cases']
    bounds = []
    for name, family in (
        ('pathological_perfect_cube', {'percolating': 1}),
        ('pathological_jittered_cube', {'channel': 1, 'mouth': 49}),
    ):
        case = cases[name]
        assert case['catalogue']['public_families'] == family
        assert len(case['openings']) == 49
        assert len({o['component_id'] for o in case['openings']}) == 1
        assert all(o['patch_ids'] for o in case['openings'])
        (transition,) = [r for r in case['intervals'] if r['status'] == 'unresolved']
        bounds.append([F(transition[k][0]) for k in ('arc_start_nm', 'arc_end_nm')])
    a, b = bounds
    assert max(a[0], b[0]) <= min(a[1], b[1])
