"""Adversarial checks for a candidate list used only as a clipping hint."""

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from devtools.benchlab import truxy_section_audit as audit
from topomt.dfnd.core.probe_regions import ProbeAtlas
from topomt.dfnd.core.section_partition import _cells, _hull


def _fixture():
    xyz = [(0, 0, 0), (4, 0, 0), (0, 4, 0), (0, 0, 4), (1, 1, 1)]
    atlas = ProbeAtlas(xyz, [0.25, 0.25, 0.125, 0.25, 0.375], 0.125)
    mesh = SimpleNamespace(tetra_atoms=[(0, 1, 2, 3)])
    return atlas, _hull(mesh, atlas)[1]


@pytest.mark.parametrize('seeds', [(), (1,), (1, 2, 3), (4, 1, 2, 3)])
def test_exact_vertex_check_recovers_an_omitted_obstacle(seeds):
    atlas, hull = _fixture()
    expected = dict(_cells(atlas, hull, sites=[0]))[0]
    actual, stats = audit._certify(atlas, hull, 0, seeds)
    assert actual == expected
    assert bool(stats['added']) == (4 not in seeds)


def test_check_cannot_label_a_covered_cell_free():
    atlas, hull = _fixture()
    blocked = ProbeAtlas(atlas.xyz, [1, 1, 1, 1, 1000], 1)
    assert not dict(_cells(blocked, hull, sites=[0]))
    for seeds in ((), (4,)):
        assert not audit._certify(blocked, hull, 0, seeds)[0]


def test_equal_bisectors_retain_the_original_tie_and_incidence_order():
    atlas, hull = _fixture()
    tied = ProbeAtlas(atlas.xyz[:4], [1] * 4, 0)
    for i, expected in _cells(tied, hull):
        assert audit._certify(tied, hull, i, ())[0] == expected


def test_prefix_keeps_stable_equal_distance_order_and_recovers_distant_owners():
    atlas, hull = _fixture()
    reference = dict(_cells(atlas, hull))
    for i in atlas.sites:
        actual, _ = audit._certify(atlas, hull, i, None)
        assert actual == reference.get(i, ())
    tied = ProbeAtlas([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)], [1] * 4, 0)
    assert audit._prefix(tied, 0, limit=2) == [1, 2]


def test_oriented_comparison_accepts_rotation_but_rejects_reversal():
    assert audit._canonical([(2, 3, 1)]) == audit._canonical([(1, 2, 3)])
    assert audit._canonical([(2, 1, 3)]) != audit._canonical([(1, 2, 3)])


def test_saved_prefix_controls_cover_ties_and_the_bounded_protein_subset():
    evidence = Path(__file__).resolve().parents[2] / 'devguide' / 'evidence'
    saved = json.loads((evidence / 'truxy_section_audit_2026_12_27.json').read_text())
    assert saved['schema'] == 'topomt.section-hints/1'
    assert saved['clipper'] == audit.CLIPPER
    gates, contracting, reopening, protein = saved['cases']
    assert len(gates['selected']) == gates['sites'] == 6
    for arm in (contracting, reopening):
        assert arm['regular_refusal'] == 'exact_power_tie'
        assert len(arm['selected']) == arm['sites'] == 177
    assert len(protein['selected']) == 13 < protein['sites']
    assert protein['active'] == 10
    for case in saved['cases']:
        assert len(case['pairs']) == 2
        for pair in case['pairs']:
            assert pair['prefix']['order_differences'] == 0
    for pair in protein['pairs']:
        assert pair['ordinary']['added'] == 60
        assert pair['prefix']['added'] == 111
        assert pair['regular']['order_differences'] == 1
