"""Check certified axial regions through the feature and relation registries."""

import pickle

import pytest

from devtools.benchlab.motif_qualification import _capture, _state
from devtools.benchlab.side_arm_reference import fixture as side_arm
from devtools.benchlab.tube_core_fields import fixture
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('case', ['original', 'buried'])
def test_clipping_backends_agree_on_wet_dry_and_registered_containment(case):
    if 'rust' not in available_dfnd_backends():
        pytest.skip('strict Rust companion is unavailable')
    model = fixture(0.215, case)
    results = []
    for backend in ('python', 'rust'):
        topo, raw, (channel,), _ = _capture(model, backend)
        topo.register_axial_chambers(channel.feature_id, backend=backend)
        relations = topo.get_part_of_relations(channel.feature_id)
        results.append(
            (
                _state(topo, raw),
                topo.to_records(),
                [(r.child_support.key, r.mouth_id, r.portal_id) for r in relations],
                [
                    (r.volume_interval_nm3, r.portal_area_interval_nm2)
                    for r in relations
                ],
            )
        )
    assert results[0] == results[1]


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case', ['original', 'buried'])
def test_register_certified_regions_at_the_original_query(backend, case):
    topo, raw, (parent,), _ = _capture(fixture(0.215, case), backend)
    parent_id = parent.feature_id
    mouths = topo.children_of(parent_id)
    before = _state(topo, raw)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        a, b = topo.register_axial_chambers(parent_id, backend=backend)
    relations = topo.get_part_of_relations(parent_id)
    assert tuple(r.child_id for r in relations) == (a, b)
    assert {r.mouth_id for r in relations} == {m.feature_id for m in mouths}
    assert len({r.child_support for r in relations}) == 2
    assert {r.side for r in relations} == {'negative', 'positive'}
    for relation in relations:
        child = topo[relation.child_id]
        assert child.feature_type == 'chamber' and child.shape_type == 'concavity'
        assert child.dimensionality == 2
        assert child.atom_indices is None
        assert relation.kind == 'part_of' and relation.parent_id == parent_id
        assert relation.child_support == topo.get_feature_spatial_support(
            child.feature_id
        )
        assert relation.parent_support == topo.get_feature_spatial_support(parent_id)
        assert relation.child_support.context == relation.parent_support.context
        assert relation.volume_interval_nm3[0] == pytest.approx(0.0079238157896)
        assert relation.portal_area_interval_nm2[0] == pytest.approx(0.0000320950714049)
        assert topo.get_part_of_relations(child.feature_id) == (relation,)
    assert topo.children_of(parent_id) == mouths
    assert topo['CHM-1'] in topo.get_features(by='type', value='chamber')
    assert topo.register_axial_chambers(parent_id, backend=backend) == (a, b)
    assert _state(topo, raw) == before
    with pytest.raises(ValueError, match='Child must be'):
        topo.connect_features(a, parent_id)


def test_part_of_lifecycle_preserves_captured_evidence():
    original, _, (parent,), _ = _capture(fixture(0.215, 'buried'), 'python')
    parent_id = parent.feature_id
    a, b = original.register_axial_chambers(parent_id)
    first, second = original.get_part_of_relations(parent_id)
    topo = pickle.loads(pickle.dumps(original.copy(deep=False)))
    topo.rename_feature(parent_id, 'renamed-channel')
    topo.rename_feature(a, 'left-room')
    topo.rename_feature(first.mouth_id, 'left-exit')
    (renamed,) = topo.get_part_of_relations('left-room')
    assert renamed.child_id == 'left-room' and renamed.parent_id == 'renamed-channel'
    assert renamed.mouth_id == 'left-exit'
    assert renamed.child_support == first.child_support
    assert renamed.parent_support == first.parent_support
    with pytest.raises(ValueError, match='chamber'):
        topo.remove_feature('left-exit')
    with pytest.raises(ValueError, match='chamber'):
        topo.replace_feature('renamed-channel', topo['renamed-channel'].copy())
    with pytest.raises(ValueError, match='chamber'):
        topo.replace_feature('left-room', topo['left-room'].copy())
    assert topo.get_part_of_relations('left-room') == (renamed,)
    detached = topo.remove_feature('left-room')
    with pytest.raises(ValueError, match='certified'):
        topo.add_feature(detached)
    assert topo.get_part_of_relations('left-exit') == ()
    assert topo.get_part_of_relations('renamed-channel')[0].child_id == b
    replacement, remaining = topo.register_axial_chambers('renamed-channel')
    assert (
        remaining == b
        and topo.get_part_of_relations(replacement)[0].child_support
        == first.child_support
    )
    assert original.get_part_of_relations(parent_id) == (first, second)


def test_unsupported_capture_cannot_register_a_chamber():
    model, _, _ = side_arm('rejoined')
    topo, _, (channel,), _ = _capture(model, 'python')
    before = topo.to_records()
    with pytest.raises(ValueError, match='chamber'):
        topo.register_axial_chambers(channel.feature_id)
    with pytest.raises(ValueError, match='certified'):
        topo.add_new_feature('chamber')
    assert topo.to_records() == before
    assert topo.get_part_of_relations(channel.feature_id) == ()


def test_replacing_source_or_parent_cannot_retarget_the_certificate():
    model = fixture(0.215, 'original')
    topo, _, (channel,), _ = _capture(model, 'python')
    different, _, (other,), _ = _capture(model, 'python')
    assert other.source_id == channel.source_id
    data = topo.dfnd
    topo.dfnd = different.dfnd
    with pytest.raises(ValueError, match='support'):
        topo.register_axial_chambers(channel.feature_id)
    topo.dfnd = data.at_probe(puw.quantity(0.214, 'nm'), backend='python')
    with pytest.raises(ValueError, match='parent|support'):
        topo.register_axial_chambers(channel.feature_id)
    topo.dfnd = data
    topo.replace_feature(channel.feature_id, channel.copy())
    with pytest.raises(ValueError, match='support'):
        topo.register_axial_chambers(channel.feature_id)
    assert topo.get_part_of_relations(channel.feature_id) == ()
