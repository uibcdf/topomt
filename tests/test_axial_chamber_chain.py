"""Read all throat incidences without registering an arbitrary pair of children."""

import pickle
from copy import deepcopy
from dataclasses import replace
from fractions import Fraction as F
from itertools import pairwise

import pytest

from devtools.benchlab import axial_chain_readback as readback
from devtools.benchlab import axial_chain_reference as study
from devtools.benchlab import rectangular_registration as controls
from devtools.benchlab import rectangular_throats, tube_core_fields
from devtools.benchlab.motif_qualification import _capture, _state
from devtools.benchlab.side_arm_reference import fixture
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd.feature_axial_chain import _match_chain
from topomt.dfnd.feature_joint_partition import _feature_joint_partition


def _check_sum(pairs, whole):
    contributions = [controls._values(pair, 'nm**3') for pair in pairs]
    bounds = list(map(sum, zip(*contributions, strict=True)))
    controls.checked_bounds(bounds, controls._values(whole, 'nm**3'), 9)


def _conservation(topo, fid, chain):
    rooms = chain['rooms']
    whole = topo.get_feature_center_volume(fid)
    assert set().union(*(r['regions'] for r in rooms)) == set(whole['regions'])
    for rid, region in whole['regions'].items():
        pieces = [r['regions'][rid] for r in rooms if rid in r['regions']]
        _check_sum(pieces, region['interval'])
    for room in rooms:
        _check_sum(room['regions'].values(), room['volume_interval'])
    _check_sum([r['volume_interval'] for r in rooms], whole['interval'])


def _check_chain(topo, raw, parent, backend, reference):
    before = _state(topo, raw), topo.to_records()
    fid = parent.feature_id
    report = topo.get_feature_axial_capacity(
        fid, include_chamber_chain=True, include_chambers=True, backend=backend
    )
    assert report['status'] == 'resolved' and report['scientific_attribution']
    chain = report['chamber_chain']
    assert chain['status'] == 'resolved' and chain['reason'] is None
    assert chain['partition_key']
    rooms, portals = chain['rooms'], chain['portals']
    assert len(rooms) == len(reference['parts']) == len(report['cores'])
    assert len({room['part_id'] for room in rooms}) == len(rooms)
    assert len(portals) == len(rooms) - 1 == len(report['throats'])
    west, east = report['opening_ids']
    mouths = []
    for i, (room, ref) in enumerate(zip(rooms, reference['parts'], strict=True)):
        assert room['core_id'] == report['cores'][i]['core_id'] == i
        assert room['opening_ids'] == (
            [west] if not i else [east] if i == len(portals) else []
        )
        assert len(room['mouth_ids']) == len(room['opening_ids'])
        mouths.extend(room['mouth_ids'])
        sides = {}
        if i:
            sides[i - 1] = 'positive'
        if i < len(portals):
            sides[i] = 'negative'
        assert room['portal_sides'] == sides
        controls.checked_bounds(
            controls._values(room['volume_interval'], 'nm**3'), ref['volume_nm3'], 9
        )
    assert set(mouths) == {f.feature_id for f in topo.children_of(fid)}
    for i, (portal, (a, b), ref) in enumerate(
        zip(portals, pairwise(rooms), reference['portals'], strict=True)
    ):
        assert portal['part_ids'] == [a['part_id'], b['part_id']]
        assert portal['throat_index'] == i
        assert portal['position_nm'] == [ref['x_nm'], '0', '0']
        assert portal['position_nm'] == report['throats'][i]['position_nm']
        assert portal['normal'] == [1, 0, 0]
        assert report['throats'][i]['core_ids'] == [a['core_id'], b['core_id']]
        controls.checked_bounds(
            controls._values(portal['area_interval'], 'nm**2'), ref['area_nm2'], 9
        )
    if len(rooms) > 2:
        assert report['chambers']['reason'] == 'requires_one_axial_throat'
        assert report['chambers']['motifs'] == []
    else:
        assert mouths == [m['mouth_id'] for m in report['chambers']['motifs']]
    _conservation(topo, fid, chain)
    assert (_state(topo, raw), topo.to_records()) == before
    assert not topo.get_part_of_relations(fid)
    return report


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('reverse', [False, True])
def test_two_rooms_without_exterior_openings(backend, reverse):
    reference = study.frozen()
    model = study.model()
    if reverse:
        model = replace(model, atoms=tuple(reversed(model.atoms)))
    topo, raw, (parent,), _ = _capture(model, backend)
    assert parent.feature_type == 'channel'
    report = _check_chain(topo, raw, parent, backend, reference)
    observed = readback.measurements(report)
    saved = readback.frozen()['reversed' if reverse else 'original']['chain']
    for key in ('first_joins', 'incidences', 'limiting_atoms'):
        assert observed[key] == saved[key]
    for key in ('volume_nm3', 'area_nm2'):
        for bounds, prior in zip(observed[key], saved[key], strict=True):
            controls.checked_bounds(bounds, prior, 9)
    assert [c['first_join_throat_indices'] for c in report['cores']] == [
        [0],
        [0],
        [1, 2],
        [2],
    ]
    for throat, (x, _) in zip(report['throats'], study.RINGS[1:-1], strict=True):
        assert set(throat['atom_indices']) == {
            a.source_id for a in model.atoms if a.center[0] == x * study.UNIT
        }


def test_serial_closures_recover_the_independent_owners():
    rows = [
        readback.sweep(study.model(), backend) for backend in available_dfnd_backends()
    ]
    assert all(row == rows[0] for row in rows)
    assert [r['types'] for r in rows[0]] == [
        ['channel'],
        ['pocket', 'void', 'pocket'],
        ['pocket', 'void', 'void', 'pocket'],
    ]


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case', ['single', 'tied', 'unequal'])
def test_chain_transfers_to_the_three_rectangular_controls(case, backend):
    topo, raw, (parent,), _ = _capture(rectangular_throats.model(case), backend)
    _check_chain(topo, raw, parent, backend, controls.references()[case])


def test_buried_split_preserves_fractional_region_ownership_after_rename():
    topo, _, (parent,), _ = _capture(
        tube_core_fields.fixture(0.215, 'buried'), 'python'
    )
    fid = parent.feature_id
    first = topo.get_feature_axial_capacity(fid, include_chamber_chain=True)[
        'chamber_chain'
    ]
    left, right = first['rooms']
    assert left['regions'].keys() & right['regions'].keys()
    _conservation(topo, fid, first)
    topo.rename_feature(fid, 'tube')
    topo.rename_feature(left['mouth_ids'][0], 'start')
    after = topo.get_feature_axial_capacity('tube', include_chamber_chain=True)[
        'chamber_chain'
    ]
    assert after['partition_key'] == first['partition_key']
    assert after['rooms'][0]['mouth_ids'] == ['start']
    assert left['mouth_ids'] != ['start']


def test_chain_requires_explicit_request_and_complete_axial_evidence():
    source, _, _ = fixture('rejoined')
    topo, _, (parent,), _ = _capture(source, 'python')
    fid = parent.feature_id
    with pytest.raises(ArgumentError, match='include_chamber_chain'):
        topo.get_feature_axial_capacity(fid, include_chamber_chain=1)
    assert 'chamber_chain' not in topo.get_feature_axial_capacity(fid)
    result = topo.get_feature_axial_capacity(fid, include_chamber_chain=True)
    assert result['status'] == 'unavailable'
    assert 'chambers' not in result
    assert result['chamber_chain'] == dict(
        status='unavailable',
        reason='requires_resolved_axial_capacity',
        partition_key=None,
        rooms=[],
        portals=[],
    )


def test_chain_follows_a_saved_channel_and_one_renamed_mouth_under_another_unit_policy():
    ackredit = pytest.importorskip('ackredit')
    topo, _, (parent,), _ = _capture(study.model(), 'python')
    fid = parent.feature_id
    original = topo.get_feature_axial_capacity(fid, include_chamber_chain=True)[
        'chamber_chain'
    ]
    # Only round-trip the trusted in-memory capture made above.
    saved = pickle.dumps(topo)
    with (
        puw.context(standard_units=['pm', 'fs', 'radians']),
        ackredit.session('serial'),
    ):
        restored = pickle.loads(saved)
        restored.rename_feature(fid, 'channel')
        restored.rename_feature(original['rooms'][0]['mouth_ids'][0], 'west')
        result = restored.get_feature_axial_capacity(
            'channel', include_chamber_chain=True
        )
        assert result['scientific_attribution']['status'] == 'recorded'
        assert ackredit.get_attribution().to_dict()['uses']
        chain = result['chamber_chain']
        assert chain['rooms'][0]['mouth_ids'] == ['west']
        assert chain['rooms'][1:3] == original['rooms'][1:3]
        assert chain['portals'] == original['portals']
        assert chain['partition_key'] == original['partition_key']
        _conservation(restored, 'channel', chain)
    assert original['rooms'][0]['mouth_ids'] != ['west']


def test_refuse_incomplete_or_inconsistent_chains_without_exposing_a_prefix():
    topo, _, (parent,), _ = _capture(rectangular_throats.model('tied'), 'python')
    capacity = topo.get_feature_axial_capacity(parent.feature_id)
    sections = [
        (puw.quantity(list(map(F, t['position_nm'])), 'nm'), (1, 0, 0))
        for t in capacity['throats']
    ]
    cut = _feature_joint_partition(
        topo.dfnd, parent, sections, True, include_portal_areas=True
    )
    openings = {i: dict(mouth_id=None) for i in capacity['opening_ids']}
    chain = _match_chain(cut, capacity, openings)
    assert chain['status'] == 'resolved'
    a, b, c = [r['part_id'] for r in chain['rooms']]
    first, last = sorted(cut['portals'], key=lambda i: cut['portals'][i]['plane_id'])

    def rejected(damaged, reason):
        result = _match_chain(damaged, capacity, openings)
        assert result['reason'] == reason
        assert (
            not result['rooms']
            and not result['portals']
            and result['partition_key'] is None
        )

    other = deepcopy(cut)
    other['portals'][last]['part_ids'] = [a, c]
    rejected(other, 'requires_consecutive_portals')
    other = deepcopy(cut)
    other['portals'][last]['plane_id'] = other['portals'][first]['plane_id']
    rejected(other, 'requires_one_portal_per_throat')
    other = deepcopy(cut)
    other['parts'][b]['opening_ids'] = other['parts'][a]['opening_ids']
    rejected(other, 'requires_exterior_openings_at_chain_ends')
    other = deepcopy(cut)
    other['parts'][c]['sector'] = other['parts'][b]['sector']
    rejected(other, 'unassigned_axial_core')
    other = deepcopy(cut)
    other['parts'][c]['volume_interval'] = (puw.quantity(0, 'nm**3'),) * 2
    rejected(other, 'uncertain_chamber_volume')
    other = deepcopy(cut)
    other['portals'][last]['area_interval'] = (puw.quantity(0, 'nm**2'),) * 2
    rejected(other, 'uncertain_portal_area')
    rejected(dict(cut, status='bypass'), 'requires_one_connected_room_per_core')
    rejected(dict(cut, blocked_portals=[first]), 'requires_one_connected_room_per_core')

    # The integer atlas may enumerate planes in a different order than the axis.
    other = deepcopy(cut)
    other['planes'].reverse()
    for part in other['parts'].values():
        part['sector'].reverse()
    for portal in other['portals'].values():
        portal['plane_id'] = 1 - portal['plane_id']
    assert _match_chain(other, capacity, openings) == chain
