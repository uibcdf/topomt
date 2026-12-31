"""Check jointly blocked planar patches and their finite connected volumes."""

from collections import Counter
from dataclasses import replace
from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab import four_window_chamber_reference as chamber
from devtools.benchlab.probe_access_volumes import native_result
from devtools.benchlab.side_arm_reference import fixture
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd.api import _topography_from_dfnd_result


def _receive(model, backend):
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    (parent,) = topo.get_features(by='type', value='channel')
    return topo, parent


def _section(x, normal):
    return puw.quantity(list(x), 'nm'), normal


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_two_individually_bypassed_patches_jointly_separate(backend):
    model, _, _ = fixture('rejoined')
    topo, parent = _receive(model, backend)
    sections = [_section((0, y, 0), (1, 0, 0)) for y in (0, F(1, 2))]
    assert [
        topo.get_feature_section_partition(parent.feature_id, *s)['status']
        for s in sections
    ] == ['bypass', 'bypass']
    joint = topo.get_feature_joint_partition(parent.feature_id, sections)
    assert joint['status'] == 'separating'
    assert len(joint['planes']) == 1
    assert len(joint['blocked_portals']) == 2
    assert len(joint['remaining_components']) == 2
    assert sorted(r['opening_ids'] for r in joint['remaining_components']) == [[1], [2]]
    reverse = [(p, (-1, 0, 0)) for p, _ in reversed(sections)]
    assert (
        topo.get_feature_joint_partition(parent.feature_id, reverse)['partition_key']
        == joint['partition_key']
    )


def test_all_four_windows_delimit_one_chamber_with_fractional_volumes():
    topo, parent = _receive(chamber.fixture('chamber', F(3, 32)), 'python')
    necks = chamber.registration()[2]
    sections = [
        _section(p, tuple((v > 0) - (v < 0) for v in p))
        for label, p in necks.items()
        if label != 'center'
    ]
    before = topo.to_records()
    row = topo.get_feature_joint_partition(
        parent.feature_id, sections, include_volumes=True
    )
    (room,) = [r for r in row['remaining_components'] if not r['opening_ids']]
    assert len(row['remaining_components']) == 5
    assert len(room['boundary_portal_ids']) == 4
    assert len(room['regions']) > 1
    bounds = [puw.get_value(q, to_unit='nm**3') for q in room['volume_interval']]
    assert bounds == pytest.approx([0.01655509334575] * 2)
    assert topo.to_records() == before


def test_joint_query_refuses_missing_or_invalid_sections():
    model, _, _ = fixture('rejoined')
    topo, parent = _receive(model, 'python')
    for rows in ([], [(None, (1, 0, 0))], [_section((0, 0, 0), (0, 0, 0))]):
        with pytest.raises(ArgumentError, match='sections'):
            topo.get_feature_joint_partition(parent.feature_id, rows)


def test_shape_extent_readback_keeps_competing_parts_and_source_atoms():
    model, _, _ = fixture('rejoined')
    topo, parent = _receive(model, 'python')
    fid = parent.feature_id
    cuts = [_section((0, 0, 0), (1, 0, 0))]
    report = topo.get_feature_joint_partition(fid, cuts, include_volumes=True)
    left, right = sorted(report['parts'])
    support = topo.get_feature_spatial_support(fid)
    before = topo.to_records()
    result = topo.get_feature_shape_extents(
        fid, cuts, {'cleft': [left], 'groove': [left]}, support, report['partition_key']
    )
    assert result['competing']['part_ids'] == [left]
    assert result['unassigned']['part_ids'] == [right]
    assert result['observations']['cleft']['part_ids'] == []
    assert result['observations']['groove']['part_ids'] == []
    assert set(result['competing']['support_atom_indices']) <= set(
        topo.input_context.atom_indices
    )
    assert result['competing']['support_atom_indices']
    assert result['competing']['opening_ids'] == report['parts'][left]['opening_ids']
    assert result['competing']['region_ids'] == sorted(report['parts'][left]['regions'])
    assert all(
        puw.get_value(got, to_unit='nm**3') == puw.get_value(want, to_unit='nm**3')
        for got, want in zip(
            result['competing']['volume_interval'],
            report['parts'][left]['volume_interval'],
            strict=True,
        )
    )
    foreign = replace(support, context=replace(support.context, source_id='other'))
    with pytest.raises(ValueError, match='captured support'):
        topo.get_feature_shape_extents(
            fid,
            cuts,
            {'cleft': [left]},
            foreign,
            report['partition_key'],
        )
    assert topo.to_records() == before
    with pytest.raises(ValueError, match='partition'):
        topo.get_feature_shape_extents(fid, cuts, {'cleft': [left]}, support, 'other')
    with pytest.raises(ValueError, match='part'):
        topo.get_feature_shape_extents(
            fid, cuts, {'cleft': [12345]}, support, report['partition_key']
        )


def test_crossing_planes_block_both_fragments_of_each_original_patch():
    topo = tpm.get_topography(
        str(tpm.demo['synthetic']['thin_tube_r35.pdb']),
        method='dfnd',
        connectivity_policy='shared_faces',
        probe_radius=puw.quantity(1.4, 'angstroms'),
    )
    (parent,) = topo.get_features(by='type', value='channel')
    origin = (0, 0, 0)
    report = topo.get_feature_joint_partition(
        parent.feature_id, [_section(origin, n) for n in ((0, 1, 0), (0, 0, 1))]
    )
    assert [len(plane['blocked_patch_witnesses_nm']) for plane in report['planes']] == [
        1,
        1,
    ]
    assert Counter(
        report['portals'][p]['plane_id'] for p in report['blocked_portals']
    ) == {0: 2, 1: 2}
    assert Counter(tuple(r['opening_ids']) for r in report['remaining_components']) == {
        (1,): 2,
        (2,): 2,
    }


def test_joint_query_preserves_attribution_and_keeps_invalid_choices_atomic():
    ackredit = pytest.importorskip('ackredit')
    model, _, _ = fixture('rejoined')
    topo, parent = _receive(model, 'python')
    valid = _section((0, 0, 0), (1, 0, 0))
    outside = _section((10, 0, 0), (1, 0, 0))
    report = topo.get_feature_joint_partition(parent.feature_id, [valid, outside])
    assert report['status'] == 'unavailable' and report['unavailable_sections'] == [1]
    assert (
        not report['portals']
        and not report['parts']
        and report['partition_key'] is None
    )
    with ackredit.session('joint-section-partition'):
        report = topo.get_feature_joint_partition(parent.feature_id, [valid])
    assert report['status'] == 'bypass'
    assert report['source_attribution'] == topo.dfnd.attribution
    assert report['scientific_attribution']['status'] == 'recorded'
