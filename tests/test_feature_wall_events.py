"""Qualify exact separator event locations independently of the sampled bands."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import (
    inclined_overhang,
    paired_overhang,
    raised_wall_pass,
    staggered_overhang,
    surface_wall_sweep,
    switching_footprint,
)
from devtools.benchlab.motif_qualification import _capture, _state
from tests.test_feature_layer_passage import _at, _layer
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd.core.separator_events import _separator_schedule


def _overlaps(a, b):
    x, y = map(F, a)
    u, v = map(F, b)
    return max(x, u) <= min(y, v)


def _contacts(separator, kind):
    return [
        (event, c)
        for event in separator['events']
        for c in event['contacts']
        if c['aperture_change'] == kind
    ]


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_raised_wall_localizes_both_saddles_with_limiting_atoms(backend):
    model, settings = raised_wall_pass.fixture()
    topo, captured, (parent,), _ = _capture(model, backend)
    before = _state(topo, captured), topo.to_records()
    xs = [-settings['unit_nm'], settings['unit_nm']]
    low, _, high = settings['caps_nm']
    result = topo.get_feature_wall_events(
        parent.feature_id,
        (0, 0, 1),
        [_layer(xs, low), _layer(xs, high)],
        separators={'middle': (_at(0, 0, 0), (1, 0, 0))},
        backend=backend,
    )
    assert result['status'] == 'evaluated'
    assert result['source_attribution'] == topo.dfnd.attribution
    assert result['scientific_attribution']['references']
    wall = result['separators']['middle']
    observed = _contacts(wall, 'opens')
    reference = raised_wall_pass.read_reference()['circles']
    assert len(observed) == 2
    for (event, contact), expected in zip(observed, reference.values(), strict=True):
        assert event['order'] == 'isolated'
        assert contact['atom_indices'] == expected['atoms']
        assert all(
            _overlaps(a, b)
            for a, b in zip(
                contact['position_interval_nm'], expected['xyz_nm'], strict=True
            )
        )
        lo, hi = map(F, event['height_interval_nm'])
        assert hi - lo < F(1, 10**20)
    northern_event = observed[0][0]
    assert wall['bands'][northern_event['before_band']]['anchor_groups'] == [[0], [1]]
    after = wall['bands'][northern_event['after_band']]
    assert after['anchor_groups'] == [[0, 1]]
    (gap,) = [g for g in after['gaps'] if g['connects_opposite_anchors']]
    assert gap['region_ids']
    areas = topo.get_feature_wall_areas(parent.feature_id)
    for i in reference['north']['atoms']:
        assert any(
            row and puw.get_value(row['wall']['interval'][0], to_unit='nm**2') > 0
            for rid in gap['region_ids']
            if (row := areas['regions'][rid]['atoms'].get(i))
        )
    assert (_state(topo, captured), topo.to_records()) == before


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_gentle_incline_localizes_a_reclosure_and_reopening(backend):
    model, cfg, xs, (offset, lean) = inclined_overhang.fixture('reclosing')
    topo, _, (parent,), _ = _capture(model, backend)
    low, high = cfg['window_nm']
    result = topo.get_feature_wall_events(
        parent.feature_id,
        (0, 0, 1),
        [_layer(xs, low), _layer(xs, high)],
        separators={'wall': (_at(offset, 0, 0), (1, 0, lean))},
        backend=backend,
    )
    wall = result['separators']['wall']
    ref = inclined_overhang.read_reference()['models']['reclosing']
    for kind, expected in zip(
        ('closes', 'opens'), ref['northern_reclosure_contacts_nm'], strict=True
    ):
        ((event, contact),) = [
            (e, c)
            for e, c in _contacts(wall, kind)
            if _overlaps(e['height_interval_nm'], expected)
        ]
        assert contact['atom_indices'] == [7, 17]
        before = wall['bands'][event['before_band']]['anchor_groups']
        after = wall['bands'][event['after_band']]['anchor_groups']
        separate, joined = [[0], [1]], [[0, 1]]
        assert (before, after) == (
            (joined, separate) if kind == 'closes' else (separate, joined)
        )


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_paired_walls_retain_both_separators_at_equal_heights(backend):
    model, cfg, xs, offsets = paired_overhang.fixture()
    topo, _, (parent,), _ = _capture(model, backend)
    low, high = cfg['window_nm']
    answer = topo.get_feature_wall_events(
        parent.feature_id,
        (0, 0, 1),
        [_layer(xs, low), _layer(xs, high)],
        separators={
            name: (_at(x, 0, 0), (1, 0, 0))
            for name, x in zip(('west', 'east'), offsets, strict=True)
        },
        backend=backend,
    )
    west, east = answer['separators'].values()
    for kind in ('opens', 'closes'):
        a, b = _contacts(west, kind), _contacts(east, kind)
        assert [e['height_interval_nm'] for e, _ in a] == [
            e['height_interval_nm'] for e, _ in b
        ]
        assert a
        assert all(
            [i + paired_overhang.COPY_ID_SHIFT for i in cc['atom_indices']]
            == dd['atom_indices']
            for (_, cc), (_, dd) in zip(a, b, strict=True)
        )


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_staggered_walls_keep_their_transitions_and_upper_limit_contacts(backend):
    model, cfg, xs, offsets = staggered_overhang.fixture()
    topo, _, (parent,), _ = _capture(model, backend)
    ref = staggered_overhang.read_reference()
    result = topo.get_feature_wall_events(
        parent.feature_id,
        (0, 0, 1),
        [_layer(xs, h) for h in cfg['window']],
        separators={
            name: (_at(x, 0, 0), (1, 0, 0))
            for name, x in zip(('west_center', 'center_east'), offsets, strict=True)
        },
        backend=backend,
    )
    for name, expected in ref['transition_heights_nm'].items():
        wall = result['separators'][name]
        for kind, interval in zip(('opens', 'closes', 'opens'), expected, strict=True):
            assert (
                sum(
                    _overlaps(e['height_interval_nm'], interval)
                    for e, _ in _contacts(wall, kind)
                )
                == 1
            )
    upper = result['separators']['west_center']['boundary_contacts']['upper']
    assert sorted(c['atom_indices'] for c in upper if 'hull_contact' in c['kinds']) == [
        [5],
        [7],
    ]


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_two_exactly_tied_gaps_share_an_event_without_collapsing(backend):
    model, cfg, _ = surface_wall_sweep.fixture('symmetric')
    topo, _, (parent,), _ = _capture(model, backend)
    unit = F(cfg['lattice_unit_nm'])
    heights = [F(9, 8) * unit, F(5, 4) * unit]
    result = topo.get_feature_wall_events(
        parent.feature_id,
        (0, 0, 1),
        [_layer([-unit, unit], h) for h in heights],
        separators={'center': (_at(0, 0, 0), (1, 0, 0))},
        backend=backend,
    )
    expected = surface_wall_sweep.oracle('symmetric')
    opens = _contacts(result['separators']['center'], 'opens')
    assert len(opens) == 2 and opens[0][0] == opens[1][0]
    event = opens[0][0]
    lo, hi = map(F, event['height_interval_nm'])
    assert lo**2 <= F(expected['first_join_height2_nm2']) <= hi**2
    assert event['order'] == 'coincident'
    assert sorted(F(c['position_interval_nm'][1][0]) for _, c in opens) == [
        F(y) for _, y in expected['first_passes_xy_nm']
    ]


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_tracks_a_separator_corner_event_when_the_active_hull_face_changes(backend):
    case = switching_footprint
    topo, _, (parent,), _ = _capture(case.fixture(), backend)
    ref = case.reference()
    plane = case.PLANE
    result = topo.get_feature_wall_events(
        parent.feature_id,
        (0, 0, 1),
        [_layer(case.ENDS, h) for h in case.WINDOW],
        separators={'wall': (_at(plane.offset, 0, 0), (1, plane.yaw, plane.lean))},
        backend=backend,
    )
    exact = [ref['switch_nm']] * 2
    (event,) = [
        row
        for row in result['separators']['wall']['events']
        if row['height_interval_nm'] == exact
    ]
    (contact,) = [c for c in event['contacts'] if 'hull_vertex' in c['kinds']]
    assert contact['position_interval_nm'] == [[v, v] for v in ref['corner_nm']]
    assert contact['on_hull']
    assert contact['occluded']
    assert contact['aperture_change'] is None


def test_exact_contact_at_a_window_edge_is_kept_separately():
    coords = [(0, -1, -1), (0, 1, -1), (0, 1, 1), (0, -1, 1)]
    polygon = tuple(tuple(map(F, p)) for p in coords)
    hull = [((0, s, 0), F(1)) for s in (-1, 1)] + [((0, 0, s), F(1)) for s in (-1, 1)]
    atoms = [(i, (F(0), F(s, 2), F(0)), F(25, 64)) for i, s in [(3, -1), (8, 1)]]
    boundary, _ = _separator_schedule(
        atoms, polygon, hull, ((1, 0, 0), F(0)), (0, 0, 1), F(3, 8), F(3, 4)
    )
    (contact,) = [c for c in boundary['lower'] if 'sphere_contact' in c['kinds']]
    assert len(boundary['lower']) == 3
    assert contact['atom_indices'] == [3, 8]
    assert contact['position_interval_nm'] == [['0', '0'], ['0', '0'], ['3/8', '3/8']]
    assert contact['aperture_change'] == 'opens'


def test_invalid_wall_sweep_abstains_and_rejects_malformed_windows():
    model, settings = raised_wall_pass.fixture()
    topo, _, (parent,), _ = _capture(model, 'python')
    low, _, high = settings['caps_nm']
    xs = [-settings['unit_nm'], settings['unit_nm']]
    below, above = _layer(xs, low), _layer(xs, high)
    separator = {'middle': (_at(0, 0, 0), (1, 0, 0))}
    with pytest.raises(ValueError, match='increasing'):
        topo.get_feature_wall_events(
            parent.feature_id, (0, 0, 1), [above, below], separators=separator
        )
    result = topo.get_feature_wall_events(
        parent.feature_id,
        (0, 0, 1),
        [below, list(reversed(above))],
        separators=separator,
    )
    assert result['status'] == 'unavailable'
    assert result['reason'] == 'anchor_track_crosses_exclusion'
    assert result['separators'] == {}
