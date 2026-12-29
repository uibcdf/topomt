"""Qualify a complete chain and the two internal chambers on its captured support."""

import pickle
from dataclasses import replace
from itertools import pairwise

import pytest

from devtools.benchlab import axial_chain_reference as chain
from devtools.benchlab import rectangular_throats
from devtools.benchlab import serial_chamber_reference as study
from devtools.benchlab.motif_qualification import _capture, _state
from devtools.benchlab.rectangular_registration import checked_bounds
from devtools.benchlab.side_arm_reference import fixture
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case', ['original', 'buried', 'reversed'])
def test_complete_chain_has_one_containment_per_child(case, backend):
    source = study.model('original' if case == 'reversed' else case)
    if case == 'reversed':
        source = replace(source, atoms=tuple(reversed(source.atoms)))
    topo, raw, (channel,), _ = _capture(source, backend)
    fid = channel.feature_id
    before = _state(topo, raw)
    mouths = topo.children_of(fid)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        children = topo.register_axial_chamber_chain(fid, backend=backend)
    assert len(set(children)) == len(children) == 4
    links = topo.get_part_of_relations(fid)
    assert tuple(rel.child_id for rel in links) == children
    assert len({rel.child_support for rel in links}) == 4
    assert {m.feature_id for m in mouths} == {links[0].mouth_id, links[3].mouth_id}
    reference = chain.frozen()
    for i, (link, part) in enumerate(zip(links, reference['parts'], strict=True)):
        assert link.kind == 'part_of' and link.parent_id == fid
        assert topo[link.child_id].feature_type == 'chamber'
        assert topo.get_part_of_relations(link.child_id) == (link,)
        assert link.parent_support == topo.get_feature_spatial_support(fid)
        assert link.child_support == topo.get_feature_spatial_support(link.child_id)
        assert link.child_support.context == link.parent_support.context
        assert link.child_support.key == topo[link.child_id].source_id
        assert topo[link.child_id].atom_indices is None
        checked_bounds(link.volume_interval_nm3, part['volume_nm3'], 9)
        if i in (1, 2):
            assert link.mouth_id is link.opening_id is link.mouth_support is None
            assert link.portal_id is link.side is link.position_nm is None
            assert link.normal is link.portal_area_interval_nm2 is None
            assert [p.side for p in link.portals] == ['positive', 'negative']
        else:
            assert link.mouth_id is not None
            assert topo.get_part_of_relations(link.mouth_id) == (link,)
            assert link.mouth_support == topo.get_feature_spatial_support(link.mouth_id)
            assert len(link.portals) == 1 and link.side == link.portals[0].side
            assert link.portal_id == link.portals[0].portal_id
            assert set(topo[link.mouth_id].atom_indices) == set(
                range(4) if i == 0 else range(16, 20)
            )
    for j, (a, b) in enumerate(pairwise(links)):
        left, right = a.portals[-1], b.portals[0]
        assert (left.side, right.side) == ('negative', 'positive')
        assert left.portal_id == right.portal_id == j
        assert replace(left, side='positive') == right
        ref = reference['portals'][j]
        assert left.position_nm == (ref['x_nm'], '0', '0')
        checked_bounds(left.area_interval_nm2, ref['area_nm2'], 9)
    assert topo.children_of(fid) == mouths
    assert before == _state(topo, raw)
    with pytest.raises(ValueError, match='requires_one_axial_throat'):
        topo.register_axial_chambers(fid, backend=backend)
    assert topo.get_part_of_relations(fid) == links


@pytest.mark.parametrize('case', ['single', 'tied', 'unequal'])
def test_new_registration_reuses_the_original_pair_and_both_three_room_controls(case):
    topo, _, (channel,), _ = _capture(rectangular_throats.model(case), 'python')
    fid = channel.feature_id
    fresh = topo.copy()
    if case == 'single':
        pair = topo.register_axial_chambers(fid)
        prior = topo.get_part_of_relations(fid)
        assert topo.register_axial_chamber_chain(fid) == pair
        assert topo.get_part_of_relations(fid) == prior
        assert fresh.register_axial_chamber_chain(fid) == pair
        assert fresh.register_axial_chambers(fid) == pair
        assert fresh.get_part_of_relations(fid) == prior
    else:
        assert len(topo.register_axial_chamber_chain(fid)) == 3
        left, middle, right = topo.get_part_of_relations(fid)
        assert middle.mouth_id is None and left.mouth_id != right.mouth_id
        assert [p.portal_id for p in middle.portals] == [0, 1]


def test_rename_snapshot_removal_and_readmission_preserve_orientation_and_survivors():
    topo, _, (parent,), _ = _capture(study.model('original'), 'python')
    a, b, c, d = topo.register_axial_chamber_chain(parent.feature_id)
    before = topo.get_part_of_relations(parent.feature_id)
    saved = pickle.loads(pickle.dumps(topo.copy()))
    saved.rename_feature(parent.feature_id, 'tube')
    saved.rename_feature(c, 'middle')
    saved.rename_feature(before[-1].mouth_id, 'exit')
    assert saved.register_axial_chamber_chain('tube') == (a, b, 'middle', d)
    assert saved.get_part_of_relations('exit')[0].child_id == d
    for key in ('tube', 'exit'):
        with pytest.raises(ValueError, match='chamber'):
            saved.remove_feature(key)
        with pytest.raises(ValueError, match='chamber'):
            saved.replace_feature(key, saved[key].copy())
    saved.remove_feature(b)
    assert [r.child_id for r in saved.get_part_of_relations('tube')] == [a, 'middle', d]
    assert saved.register_axial_chamber_chain('tube') == (a, b, 'middle', d)
    after = saved.get_part_of_relations('tube')
    assert [r.child_support for r in after] == [r.child_support for r in before]
    assert [r.portals for r in after] == [r.portals for r in before]
    assert topo.get_part_of_relations(parent.feature_id) == before


def test_uncertified_input_and_late_failure_do_not_leave_partial_children(monkeypatch):
    source, _, _ = fixture('rejoined')
    topo, _, (parent,), _ = _capture(source, 'python')
    before = topo.to_records()
    with pytest.raises(ArgumentError):
        topo.register_axial_chamber_chain(parent.feature_id, backend='wrong')
    with pytest.raises(ValueError, match='chain'):
        topo.register_axial_chamber_chain(parent.feature_id)
    assert topo.to_records() == before
    topo, _, (parent,), _ = _capture(study.model('original'), 'python')
    fid = parent.feature_id
    before = topo.to_records()
    data = topo.dfnd
    topo.dfnd = _capture(study.model('original'), 'python')[0].dfnd
    with pytest.raises(ValueError, match='support|capture'):
        topo.register_axial_chamber_chain(fid)
    topo.dfnd = data
    add = topo._add_feature

    def fail(chamber, support):
        add(chamber, support)
        if chamber.feature_id == 'CHM-3':
            raise RuntimeError('interrupted after insertion')

    with monkeypatch.context() as m:
        m.setattr(topo, '_add_feature', fail)
        with pytest.raises(RuntimeError, match='interrupted'):
            topo.register_axial_chamber_chain(fid)
    assert topo.to_records() == before and not topo.get_part_of_relations(fid)
    assert not topo.get_features(by='type', value='chamber')
    assert topo.register_axial_chamber_chain(fid) == (
        'CHM-1',
        'CHM-2',
        'CHM-3',
        'CHM-4',
    )


def test_absent_terminal_mouth_prevents_the_entire_chain():
    topo, _, (channel,), _ = _capture(study.model('original'), 'python')
    fid = channel.feature_id
    topo.remove_feature(max(m.feature_id for m in topo.children_of(fid)))
    before = topo.to_records()
    with pytest.raises(ValueError, match='Mouth|mouth|opening'):
        topo.register_axial_chamber_chain(fid)
    assert topo.to_records() == before and not topo.get_part_of_relations(fid)


def test_legacy_pair_state_keeps_the_oriented_support_and_rejects_unknown_sides():
    topo, _, (channel,), _ = _capture(rectangular_throats.model('single'), 'python')
    left, _ = topo.register_axial_chambers(channel.feature_id)
    (record,) = topo.get_part_of_relations(left)
    # The previous frozen slots ended at the single portal's area.
    restored = object.__new__(type(record))
    restored.__setstate__(record.__getstate__()[:-1])
    assert restored == record and len(restored.portals) == 1
    topo._part_of[left] = replace(restored, side='unknown')
    with pytest.raises(ValueError, match='support'):
        topo.get_feature_atom_contacts(left)
