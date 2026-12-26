"""Check composition on the exposed wall independently of the atom support."""

import gzip
import json
import pickle
from dataclasses import replace
from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.tube_core_fields import fixture
from devtools.benchlab.two_chamber_tube import CASE
from tests.test_feature_face_contacts import _result
from tests.test_feature_opening_areas import _bounds, _overlap
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result


def _tetrahedron():
    # Equal solid angles. Squared expanded radii are in the ratio 4:9:16:25.
    net = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)], 'nm'),
        puw.quantity([1 / 8, 2 / 8, 3 / 8, 4 / 8], 'nm'),
        atom_indices=[25, 4, 31, 7],
    )
    raw = net.get_topography(
        query=DFNDQuery(probe_radius=1 / 8, connectivity_policy='shared_faces'),
        backend='python',
        workers=1,
        min_size=0,
    )
    topo = _topography_from_dfnd_result(None, net, raw)
    (fid,) = [f for f in topo if topo[f].feature_type != 'mouth']
    return topo, fid


def _encloses(share, expected):
    lo, hi = share['interval']
    assert 0 <= lo <= expected <= hi <= 1
    assert lo <= share['value'] <= hi
    assert F(hi) - F(lo) <= F(1, 10**12)


def test_counts_and_areas_preserve_their_own_denominators():
    topo, fid = _tetrahedron()
    profile = topo.get_feature_wall_profile(fid)
    assert profile.wall_atom_indices == (4, 7, 25, 31)
    labels = {25: 'A', 4: 'A', 31: 'B', 7: 'B'}
    row = profile.composition(
        labels, label_source='synthetic', source_id=profile.source_id
    )
    assert row['source_id'] == topo.input_context.source_id
    assert row['feature_id'] == fid
    assert row['label_source'] == 'synthetic'
    assert row['atoms'][25]['label'] == 'A'
    assert row['atoms'][25]['region_ids']
    assert row['total']['count'] == 4
    assert row['unknown']['count'] == 0
    a = row['labels']['A']
    assert a['atom_indices'] == (4, 25)
    assert a['count'] == 2
    for kind, share in [('count', F(1, 2)), ('wall', F(13, 54)), ('contact', F(5, 30))]:
        _encloses(row['coverage'][kind], 1)
        _encloses(a['fraction_of_known'][kind], share)
        assert a['possible_fraction'][kind] == a['fraction_of_known'][kind]['interval']

    labels[4] = None
    missing = profile.composition(labels, label_source='missing')
    assert missing['unknown']['atom_indices'] == (4,)
    assert missing['atoms'][4]['label'] is None
    for kind, part, other, unknown in [
        ('count', 1, 2, 1),
        ('wall', 4, 41, 9),
        ('contact', 1, 25, 4),
    ]:
        total = part + other + unknown
        _encloses(missing['coverage'][kind], F(part + other, total))
        target = missing['labels']['A']
        _encloses(target['fraction_of_known'][kind], F(part, part + other))
        lo, hi = target['possible_fraction'][kind]
        assert lo <= F(part, total) <= F(part + unknown, total) <= hi
        assert hi - lo == pytest.approx(unknown / total)
    assert row['atoms'][4]['label'] == 'A'


@pytest.mark.parametrize('case', ['original', 'buried', 'offset'])
def test_two_chambers_against_the_frozen_independent_flux_per_atom(case):
    model = fixture(0.215, 'buried' if case == 'buried' else 'original')
    if case == 'offset':
        model = replace(
            model,
            atoms=tuple(
                replace(a, center=(F(1, 32), *a.center[1:])) if a.center[0] == 0 else a
                for a in model.atoms
            ),
        )
    capture = _capture(replace(model, atoms=model.atoms[::-1]))
    (channel,) = [k for k in capture if capture[k].feature_type == 'channel']
    ids = capture.register_axial_chambers(channel, backend='python')
    frozen = json.loads(
        gzip.decompress((CASE / 'chamber_atom_roles_v1.json.gz').read_bytes())
    )
    ref = next(c for c in frozen['cases'] if c['case'] == case)
    labels = {i: 'A' if 4 <= i < 8 else 'B' for i in range(12)}
    if case == 'buried':
        labels.update(dict.fromkeys(range(12, 16), 'buried'))
    for fid, expected in zip(ids, ref['chambers'], strict=True):
        profile = capture.get_feature_wall_profile(fid)
        row = profile.composition(labels, label_source='middle ring')
        assert row['part_of'].child_id == fid
        assert row['part_of'].parent_id == channel
        # Reversing the source order changes the mesh key. Compare supports
        # within this capture and use original atom IDs across captures.
        assert row['part_of'].child_support == capture.get_feature_spatial_support(fid)
        assert sorted(row['atoms']) == expected['wall_atom_indices']
        assert row['total']['count'] == 8
        assert row['labels']['A']['count'] == 4
        if case == 'buried':
            assert row['labels']['buried']['count'] == 0
            assert _bounds(row['labels']['buried']['wall']) == (0, 0)
            _encloses(row['labels']['buried']['fraction_of_known']['wall'], 0)
        for label, group in row['labels'].items():
            members = [a for a in model.atoms if labels[a.source_id] == label]
            for kind in ('wall', 'contact'):
                ref_area = [F(0), F(0)]
                for atom in members:
                    item = expected['atoms'][str(atom.source_id)]
                    scale = (atom.radius / (atom.radius + model.probe)) ** 2
                    for j, val in enumerate(item['reference_wall_nm2']):
                        ref_area[j] += F(val) * (scale if kind == 'contact' else 1)
                _overlap(_bounds(group[kind]), tuple(ref_area))
        if case == 'offset':
            side = 0 if fid == ids[0] else 1
            expected_share = (0.4395, 0.4509)[side]
            assert row['labels']['A']['fraction_of_known']['wall'][
                'value'
            ] == pytest.approx(expected_share, abs=0.00005)
            if side == 0:
                partial = profile.composition(
                    {i: name for i, name in labels.items() if i != 4},
                    label_source='unassigned ring atom',
                )
                a = partial['labels']['A']
                known = partial['coverage']['wall']['value']
                assert known == pytest.approx(0.8901, abs=0.00005)
                assert a['fraction_of_known']['wall']['value'] == pytest.approx(
                    0.3703, abs=0.00005
                )
                assert a['possible_fraction']['wall'] == pytest.approx(
                    (0.3296, 0.4395), abs=0.00005
                )
        else:
            pairs = []
            for pair in ((4, 5), (4, 7)):
                names = {
                    i: 'A' if i in pair else 'B' for i in profile.wall_atom_indices
                }
                pairs.append(
                    profile.composition(names, label_source='pair')['labels']['A']
                )
            assert pairs[0]['atom_indices'] != pairs[1]['atom_indices']
            _overlap(*(_bounds(p['wall']) for p in pairs))


def test_pockets_have_different_walls_despite_identical_support():
    topo = _result(1.4)
    before = topo.to_records()
    rows = [
        topo.get_feature_wall_profile(fid).composition({2: 'X'}, label_source='marker')
        for fid in topo
        if topo[fid].feature_type == 'pocket'
    ]
    assert sorted(row['labels']['X']['count'] for row in rows) == [0, 1]
    assert all(row['structure_index'] == 0 for row in rows)
    empty = next(row for row in rows if not row['known']['count'])
    assert empty['unknown']['count'] == 4
    assert empty['labels']['X']['fraction_of_known']['wall']['status'] == 'undefined'
    assert empty['labels']['X']['possible_fraction']['wall'] == (0, 1)
    _encloses(empty['coverage']['wall'], 0)
    assert topo.to_records() == before


def test_historical_composition_reuses_geometry_and_keeps_attribution(monkeypatch):
    ackredit = pytest.importorskip('ackredit')
    topo, fid = _tetrahedron()
    profile = topo.get_feature_wall_profile(fid)
    saved = pickle.dumps(profile)
    other, _ = _tetrahedron()
    with pytest.raises(ValueError, match='source'):
        profile.composition(
            {}, label_source='other', source_id=other.input_context.source_id
        )
    topo.rename_feature(fid, 'changed')

    def forbidden(*args, **kwargs):
        pytest.fail('Relabeling and readback must not integrate a new wall')

    monkeypatch.setattr('topomt.dfnd.wall_areas._measure', forbidden)
    with (
        ackredit.session('wall-profile'),
        puw.context(standard_units=['pm', 'fs', 'radians']),
    ):
        restored = pickle.loads(saved)
        row = restored.composition({}, label_source='unavailable')
        assert row['feature_id'] == fid and not row['labels']
        assert row['unknown']['atom_indices'] == profile.wall_atom_indices
        assert row['source_attribution'] == topo.dfnd.attribution
        assert row['wall_attribution'] == tpm.get_attribution(profile)
        assert {
            r['context']['method'] for r in tpm.get_attribution(row)['references']
        } == {'component_analysis'}
        assert _bounds(row['known']['contact']) == (0, 0)
        row['atoms'].clear()
        row['wall_attribution'].clear()
        new = restored.composition({25: 'A'}, label_source='partial')
        assert new['wall_attribution'] and new['atoms'][25]['label'] == 'A'
        assert pickle.loads(pickle.dumps(new))['label_source'] == 'partial'
    monkeypatch.setattr(tpm._ackredit, 'backend', lambda: None)
    row = restored.composition({}, label_source='unavailable')
    assert tpm.get_attribution(row)['status'] == 'unavailable'


def test_invalid_label_or_mapping_never_silently_reassigns_a_source_atom():
    topo, fid = _tetrahedron()
    profile = topo.get_feature_wall_profile(fid)
    for invalid in (
        [1, 2],
        {'4': 'A'},
        {False: 'X'},
        {-1: 'X'},
        {25: ''},
        {4: ' '},
        {4: ['A', 'B']},
    ):
        with pytest.raises(ArgumentError):
            profile.composition(invalid, label_source='test')
    with pytest.raises(ArgumentError):
        profile.composition({}, label_source=' ')
    with pytest.raises(ValueError, match='atom'):
        profile.composition({0: 'A'}, label_source='local indices')


def test_uncertain_areas_and_absent_denominators_keep_distinct_statuses():
    from topomt.topography.wall_profile import _fractions, _share

    zero, one = (F(0), F(0)), (F(1), F(1))
    assert _share(zero, zero) == dict(status='undefined', interval=None, value=None)
    for area in [(F(0), F(1, 10**14)), (F(1), F(2))]:
        result = _share(area, one)
        assert result['status'] == 'unresolved'
        assert result['value'] is None and result['interval'] is not None
    unresolved = _share((F(0), F(1)), zero)
    assert unresolved == dict(status='unresolved', interval=None, value=None)
    fractions, possible = _fractions({'wall': zero}, {'wall': zero}, {'wall': zero})
    assert possible['wall'] is None and fractions['wall']['status'] == 'undefined'


def test_profile_requires_the_original_source_even_if_the_mesh_matches():
    topo, fid = _tetrahedron()
    other, _ = _tetrahedron()
    topo.dfnd = other.dfnd
    with pytest.raises(ValueError, match='source'):
        topo.get_feature_wall_profile(fid)
