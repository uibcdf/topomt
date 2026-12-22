"""Check continuous interval logic independently of the DFND slab solver."""

from fractions import Fraction as F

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
