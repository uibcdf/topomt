"""Compare both sides of every shared portal with independent slab geometry."""

import pickle
from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import axial_chain_reference as chain
from devtools.benchlab import serial_chamber_reference as study
from devtools.benchlab.motif_qualification import _capture, _state
from devtools.reference_validator.verify._interval import _exact
from tests.test_chamber_pose import _bounds as _volume
from tests.test_chamber_pose import _cap
from tests.test_feature_atom_contacts import _check_locations, _exact_witnesses
from tests.test_feature_opening_areas import _bounds, _overlap, _sum
from tests.test_feature_pose import _check, _evaluate
from tests.test_feature_wall_patches import _check_areas
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd.core.probe_regions import ProbeAtlas
from topomt.dfnd.core.section_partition import _clipped_free_carrier_volume
from topomt.dfnd.feature_axial_chambers import _lattice_cuts


def test_one_carrier_can_span_both_cuts_with_no_vertex_inside_the_room():
    atlas = ProbeAtlas([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)], [F(1, 8)] * 4, 0)
    # The slab avoids every ball. Its sections have area (1 - x)**2 / 2.
    cuts = _lattice_cuts((((-4, 0, 0), -1), ((4, 0, 0), 3)), atlas)
    volume = (F(3, 4) ** 3 - F(1, 4) ** 3) / 6
    for order in (cuts, cuts[::-1]):
        lo, hi = _clipped_free_carrier_volume(atlas, (0, 1, 2, 3), order)
        assert 0 < lo <= volume <= hi and hi - lo < F(1, 10**10)


@pytest.fixture(
    scope='module',
    params=[
        (case, b) for case in ('original', 'buried') for b in available_dfnd_backends()
    ],
)
def serial(request):
    name, backend = request.param
    model = study.model(name)
    topo, raw, (parent,), _ = _capture(model, backend)
    children = topo.register_axial_chamber_chain(parent.feature_id, backend=backend)
    return name, model, topo, raw, parent.feature_id, children


def _check_site_contacts(topo, fid, model, expected, i):
    row = topo.get_feature_atom_contacts(fid)
    (link,) = topo.get_part_of_relations(fid)
    assert row['part_of'] == link
    assert (
        row['wall_atom_indices']
        == row['contactable_atom_indices']
        == list(range(4 * i, 4 * i + 8))
    )
    assert row['support_atom_indices'] == sorted(
        {a for r in row['regions'].values() for a in r['atom_indices']}
    )
    lo, hi = [F(chain.RINGS[j][0]) * chain.UNIT for j in (i, i + 1)]
    for region in row['regions'].values():
        assert lo < F(region['witness_nm'][0]) < hi
        for hit in region['atoms'].values():
            assert lo <= F(hit['approach_nm'][0]) <= hi
            for point in hit['chord_nm'] or [hit['limit_nm']]:
                assert lo <= F(point[0]) <= hi
    _exact_witnesses(model, row)
    _check_locations(topo, row)
    for j, ref in enumerate(expected['atoms']):
        atom = row['atoms'][j]
        assert atom['kind'] == ref['kind']
        for field in ('wall', 'contact'):
            _overlap(_bounds(atom[field]), tuple(map(F, ref[field + '_nm2'])))
    return row


def test_serial_wall_contacts_conserve_each_atom_and_both_surfaces(serial):
    name, model, topo, raw, parent, ids = serial
    before = _state(topo, raw)
    whole = topo.get_feature_atom_contacts(parent)
    expected = study.frozen()[name]
    rooms = [
        _check_site_contacts(topo, fid, model, expected[i], i)
        for i, fid in enumerate(ids)
    ]
    for field in ('wall', 'contact'):
        _overlap(_bounds(whole[field]), _sum(_bounds(r[field]) for r in rooms))
        for j in whole['atoms']:
            _overlap(
                _bounds(whole['atoms'][j][field]),
                _sum(_bounds(r['atoms'][j][field]) for r in rooms),
            )
    if name == 'buried':
        assert any(
            set(r['support_atom_indices']) - set(r['wall_atom_indices']) for r in rooms
        )
        assert set(rooms[1]['regions']) & set(rooms[2]['regions'])
    assert _state(topo, raw) == before


def test_serial_patches_and_profile_respect_both_boundaries(serial):
    _, model, topo, _, _, ids = serial
    labels = {a.source_id: str(a.source_id // 4) for a in model.atoms}
    for child in ids[1:3]:
        (link,) = topo.get_part_of_relations(child)
        surface = topo.get_feature_wall_patches(child)
        assert surface['part_of'] == link
        _check_areas(topo, child, surface)
        profile = topo.get_feature_wall_profile(child)
        result = profile.composition(labels, label_source='ring')
        assert result['part_of'] == link


def test_pose_ball_on_the_middle_cut_is_bisected_and_conserves_the_parent(serial):
    name, _, topo, _, parent, children = serial
    radius = F(1, 512)
    xyz = [(float(-16 * chain.UNIT), 0, 0)]
    half = _cap(radius, radius)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        results = [
            _evaluate(topo, fid, xyz, [float(radius)]) for fid in (parent, *children)
        ]
    whole, *rooms = [r['occupancy'] for r in results]
    _check(whole['occupied_volume'], _cap(radius, 2 * radius))
    for i, room in enumerate(rooms):
        _check(room['occupied_volume'], half if i in (1, 2) else _exact(0))
    for key in ('occupied_volume', 'reference_volume'):
        _overlap(_volume(whole[key]), _sum(_volume(r[key]) for r in rooms))
    if name == 'buried':
        assert all(r['clipped_tetrahedron_ids'] for r in rooms)


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_two_clips_survive_reordering_and_snapshot(backend):
    model = study.model('original')
    model = replace(model, atoms=model.atoms[::-1])
    topo, _, (parent,), _ = _capture(model, backend)
    ids = topo.register_axial_chamber_chain(parent.feature_id, backend=backend)
    saved = pickle.loads(pickle.dumps(topo))
    saved.rename_feature(ids[1], 'inside')
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        _check_site_contacts(saved, 'inside', model, study.frozen()['original'][1], 1)
    link = saved.get_part_of_relations('inside')[0]
    first, last = link.portals
    saved._part_of['inside'] = replace(
        link, _interior_portals=(first, replace(last, position_nm=('0', '0', '0')))
    )
    with pytest.raises(ValueError, match='support'):
        saved.get_feature_wall_areas('inside')
    with pytest.raises(ValueError, match='support'):
        saved.get_feature_pose_evaluator('inside')
