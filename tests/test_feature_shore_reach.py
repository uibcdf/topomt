"""Read local and remote reach on the same genuine wet parent."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import passage_banks as passage
from devtools.benchlab.component_shore_reach import _component_reach
from devtools.benchlab.shore_reach import _shore_inputs
from devtools.reference_validator.model import Tetrahedron, _determinant
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
)
from tests.test_component_shore_reach import _asymmetric, _query
from tests.test_dfnd_contact_controls import _FIVE, _PYRAMIDS, _UNIT
from tests.test_feature_face_contacts import _result
from tests.test_feature_local_beaches import _EXPECTED, _points
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd.api import _topography_from_dfnd_result


def _capture(data, backend='python'):
    query = data.dfn.query.replace(dry_adjacency='positive_area')
    raw = data.network.get_topography(
        query=query, backend=backend, workers=1, min_size=0
    )
    return _topography_from_dfnd_result(None, data.network, raw)


def _parents(topo):
    return [key for key in topo if topo[key].feature_type != 'mouth']


def _planes(cell, p):
    assert contains(cell, p)
    vectors = [tuple(a - b for a, b in zip(v, p)) for v in cell.vertices]
    return sum(_determinant(*(vectors[:i] + vectors[i + 1 :])) == 0 for i in range(4))


def _check_pose(model, topo, result, shore, pose, target, *, local=False):
    wet, dry = target
    graph = topo.dfnd.dfn.region_graph
    rid = pose['region_id']
    node = graph['nodes'][rid]
    source = result['sources'][rid]
    tid = node['tetrahedron_id']
    assert (
        source['tetrahedron_id'] == tid
        and node['component_id'] == result['component_id']
    )
    assert (tid == shore['wet_tetrahedron_id']) == local
    assert source['atom_indices'] == graph['cells'][tid]['atom_indices']
    by_id = {a.source_id: a.center for a in model.atoms}
    carrier = Tetrahedron(tuple(by_id[i] for i in source['atom_indices']))
    (x,) = _points(pose, 'center_nm')
    q, y = _points(pose, 'beach_nm', 'past_beach_nm')
    assert point_is_free(model, x) and _planes(carrier, x) == 0
    assert _planes(wet, q) == _planes(dry, q) == 1 and _planes(dry, y) == 0
    assert max(_squared(x, q), _squared(x, y)) < model.probe**2
    return x


def _overlap(model, topo, result, shore, target):
    shared = shore['overlap']
    assert shared['status'] == 'witnessed'
    centers = []
    for group in ('local', 'remote'):
        pose = dict(
            shared[group],
            beach_nm=shared['beach_nm'],
            past_beach_nm=shared['past_beach_nm'],
        )
        centers.append(
            _check_pose(
                model, topo, result, shore, pose, target, local=group == 'local'
            )
        )
    assert centers[0] != centers[1]
    return centers


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('radius,status', [(F(1, 2), 'reached'), (F(1, 16), 'gap')])
def test_only_remote_source_or_gap_at_same_center_geometry(backend, radius, status):
    model, data = _asymmetric(radius)
    topo = _capture(data, backend)
    (fid,) = _parents(topo)
    faces = topo.get_feature_face_contacts(fid)
    (pid,) = [
        i
        for i, p in faces['pieces'].items()
        if p['kind'] == 'shore' and p['sides'][0]['atom_indices'] == [0, 2, 4]
    ]
    before = topo.to_records()
    local = topo.get_feature_local_beaches(fid, piece_id=pid)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        view = topo.get_feature_shore_reach(fid, piece_id=pid)
    assert before == topo.to_records()
    assert view['feature_id'] == fid and list(view['shores']) == [pid]
    assert view['length_unit'] == 'nm' and F(view['probe_radius_nm']) == radius
    for field in (
        'mesh_key',
        'result_key',
        'component_key',
        'structure_index',
        'region_ids',
    ):
        assert view[field] == local[field]
    assert set(view['sources']) == set(view['region_ids'])
    shore = view['shores'][pid]
    assert shore['regions'] == local['shores'][pid]['regions']
    assert shore['local_status'] == 'gap'
    assert shore['status'] == shore['remote']['status'] == status
    assert shore['overlap']['status'] == 'excluded'
    row, wet, dry, _, _ = next(
        item
        for item in _shore_inputs(model, topo.dfnd)
        if item[0]['atom_indices'] == [0, 2, 4]
    )
    (ref,) = _component_reach(model, topo.dfnd, interface_id=row['dry_interface_id'])
    assert ref['status'] == status and ref['local']['status'] == 'gap'
    if status == 'reached':
        center = _check_pose(model, topo, view, shore, shore['remote'], (wet, dry))
        assert center[2] < 0
    else:
        assert F(shore['remote']['distance_lower_nm']) > radius
        coarse = topo.get_feature_shore_reach(fid, piece_id=pid, max_cuts=0)
        pending = coarse['shores'][pid]
        assert pending['local_status'] == 'gap'
        assert pending['remote'] == {'status': 'unresolved'}
        assert pending['status'] == 'unresolved'
    copy = topo.copy()
    copy.rename_feature(fid, 'renamed')
    assert copy.get_feature_shore_reach('renamed')['shores'][pid] == shore


def test_absent_remote_and_stale_support():
    _, data = _query(_FIVE, [2 * _UNIT] * 5, 5 * _UNIT, (1, 0))
    topo = _capture(data)
    (key,) = _parents(topo)
    (row,) = topo.get_feature_shore_reach(key)['shores'].values()
    assert row['status'] == row['local_status'] == 'reached'
    assert row['remote'] is row['overlap'] is None
    _, data = _asymmetric()
    topo = _capture(data)
    (key,) = _parents(topo)
    for opts in (
        {'max_cuts': True},
        {'max_cuts': 17},
        {'piece_id': False},
        {'piece_id': 999},
    ):
        with pytest.raises(ValueError):
            topo.get_feature_shore_reach(key, **opts)
    with pytest.raises(ValueError):
        topo.get_feature_shore_reach(next(k for k in topo if k != key))
    graph = topo.dfnd.dfn.region_graph
    broken = topo.copy()
    missing = broken.dfnd.dfn.region_graph
    # Removing all finite joins should fail even with the original owner labels.
    for p in missing['patches']:
        if len(p['region_ids']) == 2:
            p['region_ids'] = []
    with pytest.raises(ValueError):
        broken.get_feature_shore_reach(key)
    port = next(p for p in graph['patches'] if len(p['region_ids']) == 2)
    port['witness_nm'] = ['0', '0', '2']
    with pytest.raises(ValueError):
        topo.get_feature_shore_reach(key)


def test_two_components_with_same_carriers_keep_their_own_sources():
    xyz = list(_PYRAMIDS)
    h = F(63, 64)
    xyz[0], xyz[2] = (-h, -h, 0), (h, h, 0)
    radii = [F(1, 4)] * 3 + [F(3, 4), F(3, 2), F(3, 2)]
    model, data = _query(xyz, radii, F(5, 8), (2, 2))
    topo = _capture(data)
    targets = {
        (r['neighbor_tetrahedron_id'], r['tetrahedron_id']): (wet, dry)
        for r, wet, dry, _, _ in _shore_inputs(model, topo.dfnd)
    }
    occupied: set[int] = set()
    for key in _parents(topo):
        result = topo.get_feature_shore_reach(key)
        assert len(result['shores']) == len(result['sources']) == 2
        assert occupied.isdisjoint(result['sources'])
        occupied.update(result['sources'])
        for s in result['shores'].values():
            assert s['local_status'] == s['remote']['status'] == 'reached'
            a, b = _overlap(
                model,
                topo,
                result,
                s,
                targets[s['wet_tetrahedron_id'], s['dry_tetrahedron_id']],
            )
            assert (a[0] + a[1]) * (b[0] + b[1]) > 0
    assert len(occupied) == 4


def test_empty_attribution_and_unsupported(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    topo = _result(1.4)
    with ackredit.session('component-shore-reach'):
        for _ in range(2):
            view = topo.get_feature_shore_reach('POC-1')
            assert view['shores'] == {}
            assert view['scientific_attribution']['status'] == 'recorded'
            assert {
                r['context']['method']
                for r in view['scientific_attribution']['references']
            } == {'component_analysis'}
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    result = topo.get_feature_shore_reach('POC-1')
    assert result['scientific_attribution']['status'] == 'unavailable'
    assert result['source_attribution'] == topo.dfnd.attribution
    legacy = _result(1.4, connectivity_policy='local_capacity', dry_adjacency='face')
    with pytest.raises(ValueError, match='shared_faces'):
        legacy.get_feature_shore_reach(next(iter(legacy)))


# Exact dry interface IDs from the independent component study on these meshes.
_PASSAGES = pytest.mark.parametrize(
    'case,radius,extra,both,local_only,neither',
    [
        (passage.GROOVE, 1.4, {3, 5, 13, 29, 31, 34, 35, 37}, 13, 1, 52),
        (passage.GROOVE, 2.2, {22, 34}, 27, 1, 16),
        (passage.TUBE, 1.4, {9, 12, 19, 26, 32, 50}, 46, 0, 24),
        (passage.TUBE, 1.2, {27, 29, 33, 37, 51, 54}, 41, 0, 36),
    ],
)


@_PASSAGES
def test_frozen_passage(case, radius, extra, both, local_only, neither):
    model, data, _, _ = passage._receive(case, radius, 'python')
    topo = _capture(data)
    (key,) = _parents(topo)
    result = topo.get_feature_shore_reach(key)
    pairs = {
        (s['wet_tetrahedron_id'], s['dry_tetrahedron_id']): s
        for s in result['shores'].values()
    }
    states: Counter[tuple[str, str]] = Counter()
    additions = set()
    decisions = {}
    missing = []
    for row, wet, dry, _, polygon in _shore_inputs(model, topo.dfnd):
        sid = row['dry_interface_id']
        s = pairs.pop((row['neighbor_tetrahedron_id'], row['tetrahedron_id']))
        assert set(polygon) == {tuple(map(F, q)) for q in s['polygon_nm']}
        for rid, decision in s['regions'].items():
            decisions[sid, rid] = decision['status']
        local = s['local_status']
        remote = s['remote']['status']
        states[local, remote] += 1
        assert s['status'] == ('reached' if 'reached' in (local, remote) else 'gap')
        if remote == 'reached':
            _check_pose(model, topo, result, s, s['remote'], (wet, dry))
            if local == 'gap':
                additions.add(sid)
        else:
            assert F(s['remote']['distance_lower_nm']) > model.probe
        if local == remote == 'reached':
            if s['overlap']['status'] == 'witnessed':
                _overlap(model, topo, result, s, (wet, dry))
            else:
                missing.append(sid)
        else:
            assert s['overlap']['status'] == 'excluded'
    assert not pairs
    assert all(
        result['sources'][rid]['tetrahedron_id']
        == topo.dfnd.dfn.region_graph['nodes'][rid]['tetrahedron_id']
        for rid in result['region_ids']
    )
    assert (
        sha256(str(sorted(decisions.items())).encode()).hexdigest()
        == _EXPECTED[case, radius]
    )
    assert additions == extra
    assert states == Counter(
        {
            ('reached', 'reached'): both,
            ('reached', 'gap'): local_only,
            ('gap', 'gap'): neither,
            ('gap', 'reached'): len(extra),
        }
    )
    assert not missing, missing


def test_first_chord_contact_brackets_even_a_tangency():
    from topomt.dfnd.core.probe_regions import ProbeAtlas
    from topomt.dfnd.core.shore_reach import _bracket

    atlas = ProbeAtlas([(0, 0, 0)], [1], 1)
    for start, end, contact in [
        ((-4, 2, 0), (4, 2, 0), F(0)),
        ((-4, 0, 0), (4, 0, 0), F(-2)),
        ((-4, 0, 0), (0, 0, 0), F(-2)),
    ]:
        free, blocked = _bracket(atlas, 0, start, end)
        assert atlas.power(free, 0) > 0 >= atlas.power(blocked, 0)
        assert free[0] < contact <= blocked[0]
        assert blocked[0] - free[0] <= F(4, 2**40)
    assert _bracket(atlas, 0, (-4, 3, 0), (4, 3, 0)) is None


def test_two_valid_poses_need_a_shared_witness():
    from topomt.dfnd.core.shore_reach import _common_point

    a = (1, (-1, 0, 0), (-1, 0, 0))
    b = (2, (1, 0, 0), (1, 0, 0))
    assert _common_point(a, b, F(1)) is None
    assert _common_point(a, b, F(2)) == (0, 0, 0)


def test_separation_uses_an_outward_rounding_margin():
    from topomt.dfnd.core.shore_reach import _projectable, _separated

    zero = _projectable([(0, 0, 0)])
    # The two rounded endpoints straddle one grid step even when the
    # exact separation falls below the requested bound.
    for offset in (F(0), -F(1, 2**60), F(1, 2**60)):
        a = _projectable([(offset, offset, 0)])
        b = _projectable([(1 + offset - F(1, 2**61), 1 + offset, 0)])
        assert not _separated(a, b, F(2))
    assert _separated(zero, _projectable([(3, 0, 0), (0, 3, 0)]), F(4))
    assert not _separated(zero, _projectable([(2, 0, 0), (0, 2, 0)]), F(4))
