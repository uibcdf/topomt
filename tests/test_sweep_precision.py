"""Exercise partial-leaf bounds for the volume swept inside a dry cell."""

from fractions import Fraction as F
from itertools import permutations

import pytest

from devtools.benchlab.component_shore_reach import _box
from devtools.benchlab.sweep_precision import _assess, _cut_volume, _fraction, _selected
from devtools.benchlab.swept_component import _component_volume, _dry_support
from devtools.benchlab.swept_union import _measure, _refine, _Source
from devtools.reference_validator.model import point
from devtools.reference_validator.verify._interval import _exact, _Interval, _pi, _sqrt
from devtools.reference_validator.verify.edge_volume import _angle
from tests.test_sweep_refinement import _octant
from tests.test_swept_component import _ring, _split
from tests.test_swept_union import _TET, _fixed


@pytest.mark.parametrize(
    'values,expected',
    [
        ((0, 0, 0, 0), 0),
        ((-1, 0, 0, 0), 1),
        ((-1, 1, 1, 1), F(1, 8)),
        ((-1, -1, -1, 1), F(7, 8)),
        ((-1, -1, 1, 1), F(1, 2)),
        # Distinct knots. The cubic simplex CDF at zero has two terms.
        ((-2, -1, 1, 3), F(8, 15) - F(1, 8)),
        ((-2, -1, 0, 3), F(8, 10) - F(1, 4)),
    ],
)
def test_exact_fraction_below_a_plane_is_permutation_invariant(values, expected):
    assert {_fraction(v) for v in permutations(values)} == {expected}


def _verify(vertices, probe, sources, depth, expected):
    row = _cut_volume(vertices, probe, sources, depth)
    basic = _measure(vertices, probe, (sources, []), volume=True, depth=depth)
    assert row['whole'] == basic['union']
    assert row['leaves'] == basic['leaves']
    a, b = row['whole'], row['cut']
    assert a.lower < b.lower <= expected.lower <= expected.upper <= b.upper < a.upper


def test_full_sphere_and_two_overlapping_balls_are_counted_once():
    a, b = _fixed(-F(1, 2)), _fixed(F(1, 2))
    _verify(_TET, F(1), [a], 11, _pi(32) * _exact(F(4, 3)))
    _verify(_TET, F(1), [a, a, b], 11, _pi(32) * _exact(F(9, 4)))


def test_four_different_poses_at_the_corners_leave_the_middle_empty():
    poses = [_Source((v,), (v,)) for v in _TET]
    # Four disjoint unit sectors of the regular tetrahedron. Taking the
    # best pose independently at each vertex would count the whole cell.
    omega = _exact(3) * _angle(_sqrt(F(8), 256), 256) - _pi(64)
    exact = omega * _exact(F(4, 3))
    first = _cut_volume(_TET, F(1), poses, 0)['cut']
    assert first.lower < exact.lower and first.upper >= exact.upper
    _verify(_TET, F(1), poses, 10, exact)


def test_continuous_sweep_encloses_capsule_despite_empty_middle_sample():
    ends = (point((-1, 0, 0)), point((1, 0, 0)))
    exact = _pi(32) * _exact(F(10, 3))
    _verify(_TET, F(1), [_Source(ends, ends)], 11, exact)
    outer = _Source((), ends)
    row = _cut_volume(_TET, F(1), [outer], 7)
    assert row['cut'].lower == 0 and row['cut'].upper >= exact.upper


def test_refined_sources_enclose_known_octant_volume():
    model, cell, labels = _octant()
    vertices = tuple(map(point, [(0, 0, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2)]))
    expected = _exact(F(4, 3)) - _pi(32) / _exact(6)
    for level in (0, 3):
        s = _refine(cell, model.atoms[0], model.probe, labels, 7, level)
        _verify(vertices, model.probe, [s], 9, expected)


def test_empty_and_distant_sources_and_an_exact_tangency():
    tetra = tuple(map(point, [(0, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 0)]))
    for sources in ([], [_fixed(-10)]):
        assert _cut_volume(tetra, F(1), sources, 0)['cut'] == _exact(0)
    assert _cut_volume(tetra, F(1), [_fixed(-1)], 3)['cut'].lower == 0
    with pytest.raises(ValueError, match='depth'):
        _cut_volume(tetra, F(1), [], 21)
    with pytest.raises(ValueError, match='probe'):
        _cut_volume(tetra, F(), [], 0)


def test_require_all_three_width_checks_and_proved_sign_in_nm_cubed():
    # A tenth of the lower bound, 5% of the cell and 0.5 cubic angstrom.
    for low, cell, limit in [(10, 100, 1), (80, 100, 5), (800, 1000, 5)]:
        values = _Interval(F(low, 10000), F(low + limit, 10000))
        assert _assess(values, F(cell, 10000))['status'] == 'met'
        wider = _Interval(values.lower, values.upper + F(1, 10**20))
        assert _assess(wider, F(cell, 10000))['status'] == 'unresolved'
    assert _assess(_Interval(F(), F(1, 10**20)), F(1))['status'] == 'unresolved'
    assert _assess(_exact(0), F(1))['status'] == 'met'


def test_selected_target_matches_the_full_sum_even_without_a_shore():
    model, data = _ring()
    cells = data.raw['region_graph']['cells']
    tid = next(i for i, c in enumerate(cells) if set(c['atom_indices']) == {0, 1, 4, 5})
    full = _component_volume(
        model, data, 1, volume_depth=9, source_depth=1, max_width_nm3=0
    )
    targets = {
        i: tuple(sorted(cells[i]['atom_indices'])) for i in _dry_support(model, data)
    }
    total = _exact(0)
    for target in _selected(model, data, targets, 1):
        row = _cut_volume(target['vertices'], model.probe, target['sources'], 9)
        assert row['whole'] == full['by_dry_cell_nm3'][target['tid']]
        if target['tid'] == tid:
            assert row['cut'].upper >= F(5, 432)
            assert row['cut'].lower > 0
        total += row['cut']
    assert full['bounds'].lower < total.lower < total.upper < full['bounds'].upper
    assert total.upper - total.lower < F(1, 10)
    with pytest.raises(ValueError, match='carrier'):
        _selected(model, data, {tid: (0, 1, 2, 3)}, 0)
    with pytest.raises(ValueError, match='one component'):
        _selected(*_split(), {tid: (0, 1, 4, 5)}, 0)


def test_only_skip_refinement_when_every_requested_target_is_out_of_reach():
    model, cell, labels = _octant()
    args = (cell, model.atoms[0], model.probe, labels, 7)
    far = _box([point((F(5, 2), 2, 2))])
    near = _box([point((F(5, 2) - F(1, 2**48), 2, 2))])
    root = _refine(*args, 0)
    tree = _refine(*args, 2)
    assert tree.children
    assert _refine(*args, 2, target_boxes=(far,)) == root
    assert _refine(*args, 2, target_boxes=(far, near)) == tree
