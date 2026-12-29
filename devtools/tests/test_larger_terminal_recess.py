"""Keep the entrance fixed while the interior grows in two directions."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import larger_terminal_reference as large
from devtools.benchlab import terminal_reference as end
from devtools.benchlab.corridor_path import measure
from devtools.benchlab.trench_approach import direct_fraction, routes
from devtools.benchlab.trench_recess import PITCH as H
from devtools.benchlab.trench_recess import PROBES, approaches, fixture
from devtools.reference_validator.model import Box, point


@pytest.mark.parametrize('probe', PROBES)
def test_full_and_distal_boxes_and_moving_center(probe):
    model = fixture('larger_terminal', probe)
    large.check_geometry(model)
    pts = large.positions()
    assert pts['recess'] == (6 * H, 0, -2 * H)
    assert pts['old_center'] == end.positions()['recess']
    for name, p in end.positions().items():
        if name != 'recess':
            assert pts[name] == p
    for name in end.PLANES:
        x = pts[name][0]
        crop = large.distal_box(model, x)
        assert crop.domain == Box(point((x, -2 * H, -4 * H)), point((8 * H, 2 * H, 0)))
        assert len(crop.atoms) == 5**3 - 28
        assert all(a == model.atoms[a.source_id] for a in crop.atoms)
        assert large.area(probe, name) == end.area(probe, name)
    (to_new,) = approaches('larger_terminal')
    (to_old,) = approaches('terminal')
    for path in (to_new, to_old):
        result = measure(model, path)
        assert result['clear'] == (probe < H / 2)
        lo, hi = map(F, result['capacity_nm'])
        assert lo <= H / 2 <= hi


@pytest.mark.parametrize(
    'site', [(4, 0, -2), (4, 1, -1), (6, 0, -4), (8, 1, -1), (6, 0, 0), (0, 2, 0)]
)
def test_moving_a_wall_or_opening_invalidates_the_control(site):
    model = fixture('larger_terminal', PROBES[0])
    missing = point(tuple(v * H for v in site))
    atoms = tuple(a for a in model.atoms if a.center != missing)
    assert len(atoms) == 254
    with pytest.raises(ValueError):
        large.check_geometry(replace(model, atoms=atoms))


@pytest.mark.parametrize('probe', PROBES[:2])
def test_the_entire_straight_approach_triangle_is_still_clear(probe):
    assert direct_fraction('larger_terminal', probe).lower == 1
    old = routes('terminal', probe)
    new = routes('larger_terminal', probe)
    assert new == old
    for path, clear in new.values():
        assert clear and measure(fixture('larger_terminal', probe), path)['clear']


@pytest.mark.parametrize('probe', PROBES)
def test_size_and_station_must_be_controlled_separately(probe):
    pts = large.positions()
    for case, expected in [('terminal', 1), ('larger_terminal', 4)]:
        model = fixture(case, probe)
        assert large.distance2(model, pts['old_center']) == F(5, 2) * H**2
        assert large.distance2(model, pts['recess']) == expected * H**2


def _volumes(row, section):
    full = row['full']
    if 'distal' in section:
        total = [F(v) for v in full['volume_nm3']]
        room = [F(v) for v in section['distal']['volume_nm3']]
        return (total[0] - room[1], total[1] - room[0]), room
    by_region = {c['id']: list(map(F, c['volume_nm3'])) for c in full['components']}
    return tuple(
        by_region[full['locations'][k]['region']] for k in ('middle', 'recess')
    )


@pytest.mark.parametrize('probe', PROBES)
def test_the_room_grows_behind_the_same_course(probe):
    big = large.read(probe)
    old = end.read(probe)
    opened = probe < H / 2
    assert big['full']['regions'] == (1 if opened else 2)
    assert big['full']['openings'] == 1
    small_model = fixture('terminal', probe)
    big_model = fixture('larger_terminal', probe)
    for name, section in big['slices'].items():
        base = old['slices'][name]
        assert section['x_nm'] == base['x_nm']
        small_trench, small_room = _volumes(old, base)
        big_trench, big_room = _volumes(big, section)
        assert max(small_trench[0], big_trench[0]) <= min(
            small_trench[1], big_trench[1]
        )
        assert small_room[1] < big_room[0]
        coords = [
            {m.atoms[i].center for i in cut['wall_atoms']['course']}
            for m, cut in [(small_model, base), (big_model, section)]
        ]
        assert coords[0] == coords[1]
        assert section['wall_atoms'] == end.walls(
            big_model, big['proof'], F(section['x_nm'])
        )
    for source in ('original', 'full'):
        loc = big[source]['locations']
        assert loc['old_center']['free']
        assert (loc['old_center']['region'] == loc['middle']['region']) == opened
        assert loc['recess']['free'] == (opened or source == 'full')
