"""Check how much of a bent construction course two inferred routes recover."""

import gzip
import json
from fractions import Fraction as F

from devtools.benchlab.bent_course_recovery import coverage
from devtools.benchlab.inferred_mouth_frame import CASE
from devtools.benchlab.interior_groove_course import _simplify
from devtools.reference_validator.model import point


def test_coverage_includes_round_caps_and_an_entire_parallel_span():
    leg = [(F(0), F(0)), (F(10), F(0))]
    centered = [(F(3), F(0)), (F(7), F(0))]
    parallel = [(F(0), F(1)), (F(10), F(1))]
    remote = [(F(0), F(2)), (F(10), F(2))]
    lo, hi = coverage(leg, centered, F(1))
    assert lo <= F(3, 5) <= hi
    assert hi - lo <= 2 * F(1, 2**96)
    assert coverage(leg, parallel, F(1)) == [1, 1]
    assert coverage(leg, remote, F(1)) == [0, 0]


def test_displacement_limit_can_keep_a_turn_on_a_clear_chord():
    class ClearGeometry:
        def path_is_clear(self, points):
            return True

    path = [point(p) for p in ((0, 0, 0), (1, 1, 0), (2, 0, 0))]
    assert _simplify(path, ClearGeometry()) == [path[0], path[-1]]
    assert _simplify(path, ClearGeometry(), max_displacement=F(1, 2)) == path


def test_archived_routes_preserve_abstention_and_measure_shortcuts():
    with gzip.open(CASE / 'bent_course_recovery_v1.json.gz', 'rt') as stream:
        panel = json.load(stream)

    assert [r['interior']['status'] for r in panel['bends']['deep']] == [
        'unresolved_witness_graph',
        'checked',
    ]
    deep = panel['bends']['deep'][1]['interior']
    assert F(deep['legs_by_probe_radii']['1'][1][1]) < F(1, 4)
    assert F(deep['constrained_legs_by_probe_radii']['1'][1][0]) > F(99, 100)
    shallow = panel['bends']['shallow'][1]['interior']
    assert F(shallow['constrained_legs_by_probe_radii']['1'][0][1]) < F(1, 5)
    assert (
        len(
            [
                r
                for rows in panel['bends'].values()
                for r in rows
                if r['interior']['status'] == 'checked'
            ]
        )
        == 3
    )
    for rows in panel['bends'].values():
        for row in rows:
            assert not row['mouth']['chord_free']
            assert row['families'] == {'pocket': 1, 'mouth': 1}
            if row['interior']['status'] == 'checked':
                assert not row['interior']['chord_free']
                assert row['interior']['route_status'] == 'measured'

    assert [row['opening_hull_planes'] for row in panel['corner']] == [3, 1]
    assert {row['status'] for row in panel['corner']} == {'unsupported_opening_plane'}
    assert all(row['families'] == {'pocket': 1, 'mouth': 1} for row in panel['corner'])


def test_inset_sections_recover_the_shallow_turn_and_expose_depth_dependence():
    with gzip.open(CASE / 'shallow_section_routes_v1.json.gz', 'rt') as stream:
        panel = json.load(stream)
    for cut in panel['profiles']:
        levels = {F(row['depth_in_probe_radii']): row for row in cut['sections']}
        assert all(row['route_status'] == 'measured' for row in levels.values())
        assert min(F(lo) for lo, _ in levels[F(1, 2)]['legs_by_probe_radii']['1']) > F(
            97, 100
        )
        assert max(F(hi) for _, hi in levels[F(2)]['legs_by_probe_radii']['1']) < F(
            1, 5
        )
