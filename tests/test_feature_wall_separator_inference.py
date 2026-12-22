"""Infer separating walls from registered geometry and verify the alternatives."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import (
    inclined_overhang,
    interior_wall_join,
    oblique_anchor_transfer,
    oblique_separator,
    paired_overhang,
    raised_wall_pass,
    spatial_separator,
    surface_wall_sweep,
    switching_footprint,
)
from devtools.benchlab.motif_qualification import _capture, _state
from tests.test_feature_layer_passage import _at, _layer
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


def _find(model, xs, window, backend, **kwargs):
    topo, capture, (parent,), _ = _capture(model, backend)
    before = _state(topo, capture), topo.to_records()
    out = topo.infer_feature_wall_separators(
        parent.feature_id,
        (0, 0, 1),
        [_layer(xs, h) for h in window],
        backend=backend,
        **kwargs,
    )
    assert (_state(topo, capture), topo.to_records()) == before
    return out


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_raised_wall_infers_its_plane_and_supports_the_first_join(backend):
    model, cfg = raised_wall_pass.fixture()
    unit = cfg['unit_nm']
    result = _find(model, (-unit, unit), cfg['caps_nm'][::2], backend)
    assert result['status'] == 'resolved'
    assert result['scientific_attribution']['references']
    (wall,) = result['candidates']
    assert wall['normal'] == [1, 0, 0]
    assert wall['offset_nm'] == '0'
    assert [5, 6, 7] == wall['support_atom_indices']
    (join,) = wall['supported_joins']
    assert join['atom_indices'] == [6, 7]
    assert sorted(join['gap_bounding_atoms']) == [6, 7]
    assert join['gap_region_ids']
    (motif,) = result['motifs']
    assert motif['kind'] == 'wall_pass'
    assert motif['atom_indices'] == join['atom_indices']
    assert motif['separator'] == {'normal': [1, 0, 0], 'offset_nm': '0'}


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_inclined_wall_recovers_lean_and_preserves_the_reclosure(backend):
    model, cfg, xs, (offset, lean) = inclined_overhang.fixture('reclosing')
    result = _find(model, xs, cfg['window_nm'], backend)
    assert result['status'] == 'resolved'
    (wall,) = result['candidates']
    n = wall['normal']
    assert F(n[2], n[0]) == lean and n[1] == 0
    assert F(wall['offset_nm']) / n[0] == offset
    assert any(
        c['aperture_change'] == 'closes' and c['atom_indices'] == [7, 17]
        for row in wall['events']
        for c in row['contacts']
    )


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_paired_walls_preserve_both_planes_as_ambiguous(backend):
    model, cfg, xs, offsets = paired_overhang.fixture()
    result = _find(model, (xs[0], xs[-1]), cfg['window_nm'], backend)
    assert result['status'] == 'ambiguous'
    assert [F(c['offset_nm']) for c in result['candidates']] == list(offsets)
    assert all(c['normal'] == [1, 0, 0] for c in result['candidates'])
    assert result['motifs'] == []


def test_hull_corner_switch_survives_inference():
    case = switching_footprint
    result = _find(case.fixture(), case.ENDS, case.WINDOW, 'python')
    assert result['status'] == 'resolved'
    (wall,) = result['candidates']
    n = wall['normal']
    assert (F(n[1], n[0]), F(n[2], n[0])) == (case.PLANE.yaw, case.PLANE.lean)
    assert F(wall['offset_nm']) / n[0] == case.PLANE.offset
    assert any(
        row['height_interval_nm'] == ['5/16', '5/16']
        and any('hull_vertex' in c['kinds'] for c in row['contacts'])
        for row in wall['events']
    )


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_tied_wall_joins_keep_two_distinct_atom_pairs(backend):
    model, cfg, _ = surface_wall_sweep.fixture('symmetric')
    unit = F(cfg['lattice_unit_nm'])
    result = _find(model, (-unit, unit), (F(9, 8) * unit, F(5, 4) * unit), backend)
    (wall,) = result['candidates']
    first, second = wall['supported_joins']
    assert first['event_index'] == second['event_index']
    assert first['contact_index'] != second['contact_index']
    assert first['atom_indices'] != second['atom_indices']
    assert len(result['motifs']) == 2


def test_detached_banks_keep_both_local_planes_without_selecting_one():
    model, _, _ = interior_wall_join.fixture()
    ref = interior_wall_join.read_reference()
    xs = [F(x) for x, y in ref['basins_xy_nm']]
    window = F(9, 32), F(5, 16)
    result = _find(model, xs, window, 'python')
    assert result['status'] == 'ambiguous'
    assert result['motifs'] == []
    assert [F(c['offset_nm']) for c in result['candidates']] == [
        F(-3, 8),
        F(3, 8),
    ]
    topo, _, (parent,), _ = _capture(model, 'python')
    rows = topo.get_feature_surface_passes(
        parent.feature_id,
        [a.source_id for a in model.atoms if a.center[2] == 0],
        layer_thickness=puw.quantity(F(1, 20), 'nm'),
    )
    assert rows['status'] == 'separate'


def test_exhausted_triplet_budget_returns_unresolved():
    model, cfg = raised_wall_pass.fixture()
    unit = cfg['unit_nm']
    capped = _find(model, (-unit, unit), cfg['caps_nm'][::2], 'python', max_triplets=1)
    assert capped['status'] == 'unresolved'
    assert capped['reason'] == 'triplet_budget_exceeded'
    assert capped['triplet_count'] > 1 and capped['candidates'] == []


@pytest.mark.parametrize('case', ['mixed', 'reserved'])
def test_replays_the_two_frozen_mixed_planes(case):
    model, cfg, xs, plane = spatial_separator.fixture(case)
    result = _find(model, xs, cfg['window_nm'], 'python')
    assert result['status'] == 'resolved'
    (wall,) = result['candidates']
    n = wall['normal']
    assert (F(n[1], n[0]), F(n[2], n[0])) == (plane.yaw, plane.lean)
    assert F(wall['offset_nm']) / n[0] == plane.offset


def test_already_connected_anchor_pair_needs_no_separator_search():
    model, cfg, _, _ = oblique_separator.fixture()
    topo, _, (parent,), _ = _capture(model, 'python')
    pair = oblique_anchor_transfer._anchors(model)['same_basin']
    layers = [[_at(x, y, z) for x, y in pair] for z in cfg['window_nm']]
    result = topo.infer_feature_wall_separators(parent.feature_id, (0, 0, 1), layers)
    assert result['status'] == 'unresolved'
    assert result['reason'] == 'already_connected_at_base'
    assert result['candidates'] == [] and result['triplet_count'] == 0
