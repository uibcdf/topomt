"""Read noncoplanar wall passage controls from their strict feature IDs."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import (
    inclined_overhang,
    paired_overhang,
    raised_wall_pass,
    staggered_overhang,
    switching_footprint,
)
from devtools.benchlab.motif_qualification import _capture, _state
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends


def _at(x, y, z):
    return puw.quantity([x, y, z], 'nm')


def _layer(xs, z):
    return [_at(x, 0, z) for x in xs]


def _read(topo, parent, xs, heights, backend):
    return topo.get_feature_layer_passage(
        parent.feature_id,
        (0, 0, 1),
        [_layer(xs, h) for h in heights],
        lower_plane=_at(0, 0, 0),
        backend=backend,
    )


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_raised_wall_recovers_opening_bracket_and_preserves_capture(backend):
    model, settings = raised_wall_pass.fixture()
    topo, capture, (parent,), _ = _capture(model, backend)
    before = _state(topo, capture), topo.to_records()
    reference = raised_wall_pass.read_reference()
    xs = [-settings['unit_nm'], settings['unit_nm']]
    heights = [F(row['height_nm']) for row in reference['caps'][:-1]]
    result = _read(topo, parent, xs, heights, backend)
    rows = result['layers']
    assert [row['section']['status'] for row in rows] == [
        'separate',
        'connected',
        'connected',
    ]
    assert [row['capped_volume']['status'] == 'connected' for row in rows] == [
        r['connected'] for r in reference['caps'][:-1]
    ]
    event = list(map(F, reference['circles']['north']['xyz_nm'][2]))
    assert heights[0] < event[0] <= event[1] < heights[1]
    assert result['feature_id'] == parent.feature_id
    assert f'WET-{result["component_id"]}' == parent.component_id
    assert result['normal'] == [0, 0, 1]
    assert result['lower_plane_offset_nm'] == '0'
    assert result['source_attribution'] == topo.dfnd.attribution
    assert result['scientific_attribution']['references']
    for row in rows:
        assert all(
            set(a['region_ids']) <= set(parent.region_ids) for a in row['anchors']
        )
    assert (_state(topo, capture), topo.to_records()) == before


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('name', ['reclosing', 'overlapping'])
def test_inclined_wall_distinguishes_closure_from_a_capped_pass(name, backend):
    model, config, xs, (offset, lean) = inclined_overhang.fixture(name)
    topo, _, (parent,), _ = _capture(model, backend)
    reference = inclined_overhang.read_reference()['models'][name]
    heights = config['reference_heights_nm'] + list(
        inclined_overhang.DIAGNOSTIC_HEIGHTS
    )
    result = topo.get_feature_layer_passage(
        parent.feature_id,
        (0, 0, 1),
        [_layer(xs, h) for h in heights],
        lower_plane=_at(0, 0, 0),
        separators={'wall': (_at(offset, 0, 0), (1, 0, lean))},
        backend=backend,
    )
    rows = result['layers']
    assert [r['section']['status'] == 'connected' for r in rows] == [
        r['connected'] for r in reference['slabs'] + reference['diagnostic_slabs']
    ]
    assert (rows[2]['capped_volume']['status'] == 'connected') == reference[
        'capped_at_third_height'
    ]['connected']
    closure = rows[-1]
    one_sided = rows[-2]['separators']['wall']['gaps']
    assert len(one_sided) == 1
    assert one_sided[0]['anchor_indices'] == [0]
    assert not one_sided[0]['connects_opposite_anchors']
    if name == 'reclosing':
        assert closure['section']['anchor_groups'] == [[0], [1]]
        assert closure['capped_volume']['anchor_groups'] == [[0, 1]]
        assert closure['interior_routes'][0]['route']['crossings']


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_staggered_walls_keep_three_anchors_without_losing_local_alternatives(backend):
    model, config, xs, (west, east) = staggered_overhang.fixture()
    topo, _, (parent,), _ = _capture(model, backend)
    result = topo.get_feature_layer_passage(
        parent.feature_id,
        (0, 0, 1),
        [_layer(xs, h) for h in config['heights']],
        lower_plane=_at(0, 0, 0),
        separators={
            'west': (_at(west, 0, 0), (1, 0, 0)),
            'east': (_at(east, 0, 0), (1, 0, 0)),
        },
        backend=backend,
    )
    rows = result['layers']
    reference = staggered_overhang.read_reference()
    patterns = {tuple(map(tuple, row['section']['anchor_groups'])) for row in rows}
    assert ((0, 1), (2,)) in patterns
    assert ((0,), (1, 2)) in patterns
    for row, slab in zip(rows, reference['slabs'], strict=True):
        groups = row['section']['anchor_groups']
        for label, a, b in [
            ('west_center', 0, 1),
            ('center_east', 1, 2),
            ('west_east', 0, 2),
        ]:
            assert any(a in g and b in g for g in groups) == slab['connected'][label]
        for label, reference_pair in [('west', 'west_center'), ('east', 'center_east')]:
            gaps = row['separators'][label]['gaps']
            assert (
                any(g['connects_opposite_anchors'] for g in gaps)
                == slab['connected'][reference_pair]
            )
    at_cap = rows[config['heights'].index(config['cap'])]
    assert at_cap['section']['status'] == 'separate'
    assert at_cap['capped_volume']['anchor_groups'] == [[0, 1, 2]]


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_keeps_both_gaps_at_the_upper_layer_and_rejects_a_hull_plane(backend):
    model, settings = raised_wall_pass.fixture()
    topo, _, (parent,), _ = _capture(model, backend)
    magnitude = settings['unit_nm']
    heights = settings['caps_nm']
    answer = topo.get_feature_layer_passage(
        parent.feature_id,
        (0, 0, 1),
        [_layer([-magnitude, magnitude], h) for h in heights],
        separators={
            'center': (_at(0, 0, 0), (1, 0, 0)),
            'hull': (_at(model.domain.upper[0], 0, 0), (1, 0, 0)),
        },
        backend=backend,
    )
    found = [row['separators']['center']['gaps'] for row in answer['layers']]
    assert list(map(len, found)) == raised_wall_pass.read_reference()['patch_counts']
    assert F(found[1][0]['witness_nm'][1]) > 0
    assert [F(gap['witness_nm'][1]) > 0 for gap in found[2]] == [False, True]
    assert all(gap['connects_opposite_anchors'] for gap in found[2])
    assert answer['layers'][0]['separators']['hull']['status'] == 'no_interior_chord'


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_paired_walls_keep_both_equivalent_passes(backend):
    model, config, xs, offsets = paired_overhang.fixture()
    topo, _, (parent,), _ = _capture(model, backend)
    reference = paired_overhang.read_reference()
    heights = config['reference_heights_nm']
    out = topo.get_feature_layer_passage(
        parent.feature_id,
        (0, 0, 1),
        [_layer(xs, h) for h in heights],
        lower_plane=_at(0, 0, 0),
        separators={
            name: (_at(x, 0, 0), (1, 0, 0))
            for name, x in zip(('west', 'east'), offsets, strict=True)
        },
        backend=backend,
    )
    for row, slab in zip(out['layers'], reference['slabs'], strict=True):
        connected = slab['connected']['west_east']
        assert (row['section']['status'] == 'connected') == connected
        assert list(row['separators']) == ['west', 'east']
        assert [
            any(g['connects_opposite_anchors'] for g in sep['gaps'])
            for sep in row['separators'].values()
        ] == [connected, connected]
    assert out['layers'][2]['section']['anchor_groups'] == [[0], [1], [2]]
    assert out['layers'][2]['capped_volume']['anchor_groups'] == [[0, 1, 2]]


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_separator_chord_follows_a_switch_between_hull_faces(backend):
    case = switching_footprint
    topo, _, (parent,), _ = _capture(case.fixture(), backend)
    ref = case.reference()
    plane = case.PLANE
    answer = topo.get_feature_layer_passage(
        parent.feature_id,
        (0, 0, 1),
        [_layer(case.ENDS, h) for h in case.HEIGHTS],
        separators={'wall': (_at(plane.offset, 0, 0), (1, plane.yaw, plane.lean))},
        backend=backend,
    )
    for row, slab in zip(answer['layers'], ref['slabs'], strict=True):
        assert (row['section']['status'] == 'connected') == slab['connected']
        for gap in row['separators']['wall']['gaps']:
            x, y, z = map(F, gap['witness_nm'])
            assert x == plane.x_at(y, z)


def test_layer_handles_unavailable_points_and_validates_reference_planes():
    model, settings = raised_wall_pass.fixture()
    topo, _, (parent,), _ = _capture(model, 'python')
    feature = parent.feature_id
    normal = (0, 0, 1)
    z = settings['caps_nm'][0]
    anchors = _layer([-settings['unit_nm'], settings['unit_nm']], z)
    with pytest.raises(ArgumentError, match='layers'):
        topo.get_feature_layer_passage(feature, normal, [[[0, 0, 0], anchors[0]]])
    with pytest.raises(ValueError, match='same plane'):
        topo.get_feature_layer_passage(feature, normal, [[anchors[0], _at(1, 0, 0)]])
    with pytest.raises(ValueError, match='below'):
        topo.get_feature_layer_passage(
            feature, normal, [anchors], lower_plane=_at(0, 0, z)
        )
    with pytest.raises(ValueError, match='transverse'):
        topo.get_feature_layer_passage(
            feature, normal, [anchors], separators={'parallel': (_at(0, 0, z), normal)}
        )
    out = topo.get_feature_layer_passage(
        feature, normal, [[anchors[0], _at(100, 0, z)]]
    )
    row = out['layers'][0]
    assert row['section'] == {'status': 'unavailable', 'anchor_groups': []}
    assert row['capped_volume'] is None
    assert row['interior_routes'] == []
    assert row['anchors'][1]['hull'] == 'outside'
