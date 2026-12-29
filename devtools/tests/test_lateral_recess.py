"""Verify the lateral attachment before opening any native capture."""

from dataclasses import replace
from fractions import Fraction as F
from itertools import product

import pytest

from devtools.benchlab import lateral_reference as lateral
from devtools.benchlab import terminal_reference as end
from devtools.benchlab.trench_recess import PITCH as H
from devtools.benchlab.trench_recess import PROBES, fixture
from devtools.reference_validator.model import Box, point


@pytest.mark.parametrize('probe', PROBES)
def test_same_physical_opening_on_different_hulls(probe):
    # Every external plane except the top is a complete lattice.
    # Off the common rectangle even the extended top is fully covered.
    shared = {
        (x, y)
        for x, y in product(range(-4, 5), range(-2, 3))
        if abs(x) == 4 or abs(y) == 2
    }
    for case in ('terminal', 'lateral'):
        model = fixture(case, probe)
        assert isinstance(model.domain, Box)
        assert model.domain.lower == (-4 * H, -2 * H, -3 * H)
        assert model.domain.upper == (
            (7 * H, 2 * H, 0) if case == 'terminal' else (4 * H, 5 * H, 0)
        )
        assert all(a.radius == H / 2 for a in model.atoms)
        assert all(c % H == 0 for a in model.atoms for c in a.center)
        q = (F(1, 2) + probe / H) ** 2
        assert F(1, 2) < q < 4
        lo, hi = [
            tuple(int(c / H) for c in p)
            for p in (model.domain.lower, model.domain.upper)
        ]
        sites = {tuple(int(c / H) for c in a.center) for a in model.atoms}
        for x, y, z in product(*(range(a, b + 1) for a, b in zip(lo, hi, strict=True))):
            if x in (lo[0], hi[0]) or y in (lo[1], hi[1]) or z == lo[2]:
                assert (x, y, z) in sites
            if z == 0:
                assert ((x, y, 0) in sites) == (abs(x) >= 4 or abs(y) >= 2)
        # On the common rectangle the projection to its border
        # dominates every extra site in the top two layers.
        # Deeper sites cannot reach z=0 at any tested radius.
        for x, y, z in sites:
            if z >= -1:
                nearest = (max(-4, min(4, x)), max(-2, min(2, y)))
                assert nearest in shared
                assert (*nearest, 0) in sites


@pytest.mark.parametrize('probe', PROBES)
def test_distal_models_match_after_checking_both_boxes_and_real_source_ids(probe):
    side = fixture('lateral', probe)
    terminal = fixture('terminal', probe)
    points = lateral.positions()
    assert (points['neck'], points['recess']) == (
        (0, 2 * H, -H),
        (0, F(7, 2) * H, -F(3, 2) * H),
    )
    for k in ('west', 'middle', 'east'):
        assert points[k] == end.positions()[k]
    for name, y in zip(end.PLANES, (7, 8, 9), strict=True):
        assert points[name] == (0, y * H / 4, -H)
        cropped = lateral.distal_box(side, points[name][1])
        assert len(cropped.atoms) == 67
        assert isinstance(cropped.domain, Box)
        assert cropped.domain.lower == (-2 * H, y * H / 4, -3 * H)
        assert cropped.domain.upper == (2 * H, 5 * H, 0)
        old = end.distal_box(terminal, end.positions()[name][0])
        assert {lateral.move(p) for p in old.domain.vertices} == set(
            cropped.domain.vertices
        )
        assert {lateral.move(a.center) for a in old.atoms} == {
            a.center for a in cropped.atoms
        }
        assert all(a == side.atoms[a.source_id] for a in cropped.atoms)
        assert lateral.area(probe, name) == end.area(probe, name)
    with pytest.raises(ValueError):
        lateral.distal_box(side, H)


@pytest.mark.parametrize('hole', [(3, 4, -2), (2, 2, -1), (1, 2, -1)])
def test_reduction_rejects_removed_neighbors_or_new_exterior_space(hole):
    model = fixture('lateral', PROBES[0])
    atoms = tuple(a for a in model.atoms if a.center != point([x * H for x in hole]))
    assert len(atoms) == 232
    with pytest.raises(ValueError):
        lateral.distal_box(replace(model, atoms=atoms), 2 * H)


def test_four_arc_section_requires_a_complete_ring_and_clear_axis():
    model = fixture('lateral', PROBES[0])
    lateral.check_neck(model)
    for x, z in product((-1, 0, 1), (-2, -1, 0)):
        if (x, z) == (0, -1):
            continue
        atoms = tuple(a for a in model.atoms if a.center != (x * H, 2 * H, z * H))
        with pytest.raises(ValueError):
            lateral.check_neck(replace(model, atoms=atoms))
    axis = replace(model.atoms[0], center=point((0, H, -H)))
    with pytest.raises(ValueError):
        lateral.check_neck(replace(model, atoms=(axis, *model.atoms[1:])))


@pytest.mark.parametrize('probe', PROBES)
def test_lateral_and_terminal_references_are_independent_with_matched_support(probe):
    rec = lateral.read(probe)
    old = end.read(probe)
    model = fixture('lateral', probe)
    source = fixture('terminal', probe)

    def overlaps(a, b):
        return max(F(a[0]), F(b[0])) <= min(F(a[1]), F(b[1]))

    assert rec['full']['model_sha256'] != old['full']['model_sha256']
    assert rec['full']['regions'] == (1 if probe < H / 2 else 2)
    assert rec['full']['openings'] == 1
    assert overlaps(rec['full']['volume_nm3'], old['full']['volume_nm3'])
    for label, row in rec['slices'].items():
        other = old['slices'][label]
        assert row['wall_atoms'] == end.walls(
            model, rec['proof'], F(row['y_nm']), axis=1
        )
        a, b = [
            {source.atoms[i].center for i in other['wall_atoms'][k]}
            for k in ('course', 'recess')
        ]
        c, d = [
            {model.atoms[i].center for i in row['wall_atoms'][k]}
            for k in ('course', 'recess')
        ]
        assert len(a & c) == 59 and len(a) == len(c) == 61
        assert a - c == {(4 * H, 0, -2 * H), (0, 2 * H, -H)}
        assert c - a == {(4 * H, 0, -H), (0, 2 * H, -2 * H)}
        assert {lateral.move(p) for p in b} == d
        assert {lateral.move(p) for p in a & b} == c & d
        assert len(c & d) == 4
        if probe < H / 2:
            assert overlaps(row['distal']['volume_nm3'], other['distal']['volume_nm3'])


@pytest.mark.parametrize('probe', PROBES[:2])
def test_straight_paths_into_the_same_sized_entries(probe):
    from devtools.benchlab import trench_approach as rays
    from devtools.reference_validator.verify.geometry import segment_is_free

    for which in ('terminal', 'lateral'):
        model = fixture(which, probe)
        fraction = rays.direct_fraction(which, probe)
        for x in range(-32, 33):
            u = F(x, 16)
            start = point((u * H, 0, -H / 2))
            gate = (end if which == 'terminal' else lateral).positions()['neck']
            expected = which == 'terminal' or abs(u) < 2 * fraction.lower
            assert segment_is_free(model, start, gate) == expected
        for path, expected in rays.routes(which, probe).values():
            assert (
                all(segment_is_free(model, a, b) for a, b in zip(path, path[1:]))
                == expected
            )
        assert fraction.upper - fraction.lower < F(1, 10**12)
        if which == 'terminal':
            assert fraction.lower == 1
        else:
            assert F(1, 3) < fraction.lower < fraction.upper < F(2, 3)
            assert (fraction.lower > F(1, 2)) == (probe == PROBES[0])
            assert rays.endpoints_blocked(probe)
    with pytest.raises(ValueError):
        rays.direct_fraction('lateral', PROBES[2])
