"""Local beach existence is a per-shore, per-incident-region question."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from types import SimpleNamespace

import numpy as np
import pytest

from devtools.benchlab import passage_banks as passage
from devtools.benchlab.shore_bounds import _bound_shore, _bounded_reach
from devtools.benchlab.shore_reach import _shore_inputs
from devtools.reference_validator.model import _determinant
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
)
from tests.test_dfnd_contact_controls import _UNIT, _triangulations
from tests.test_feature_face_contacts import _result
from tests.test_shore_bounds import _five
from topomt import pyunitwizard as puw
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery, available_dfnd_backends
from topomt.dfnd.api import _topography_from_dfnd_result


def _query(model, backend='python'):
    net = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(np.asarray([a.center for a in model.atoms], dtype=float), 'nm'),
        puw.quantity([float(a.radius) for a in model.atoms], 'nm'),
        atom_indices=[31, 4, 7, 99, 16],
    )
    query = DFNDQuery(
        probe_radius=float(model.probe), connectivity_policy='shared_faces'
    )
    raw = net.get_topography(query=query, backend=backend, workers=1, min_size=0)
    topo = _topography_from_dfnd_result(None, net, raw)
    (key,) = [k for k in topo if topo[k].feature_type != 'mouth']
    return topo, key


def _points(row, *keys):
    return [tuple(map(F, row[k])) for k in keys]


def _witness(row, model, wet, dry):
    x, q, y = _points(row, 'center_nm', 'beach_nm', 'past_beach_nm')
    assert point_is_free(model, x) and contains(wet, x) and not contains(dry, x)
    assert contains(wet, q) and contains(dry, q)
    assert contains(dry, y) and not contains(wet, y)
    assert max(_squared(x, q), _squared(x, y)) < model.probe**2
    # Each strict interior point lies off all four supporting planes.
    # An interior shore point belongs to just one face of each carrier.
    for cell, inside in ((wet, x), (dry, y)):
        for p, expected in ((inside, 0), (q, 1)):
            vectors = [tuple(a - b for a, b in zip(v, p)) for v in cell.vertices]
            assert (
                sum(
                    _determinant(*(vectors[:i] + vectors[i + 1 :])) == 0
                    for i in range(4)
                )
                == expected
            )
    return x, q, y


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize(
    'radius,probe,status',
    [
        (F(5, 2), F(7, 2), 'reached'),
        (F(5, 2), F(15, 4) - F(1, 2**30), 'reached'),
        (F(5, 2), F(15, 4), 'threshold'),
        (F(5, 2), F(15, 4) + F(1, 2**30), 'excluded'),
        (F(5, 2), F(31, 8), 'gap'),
        (F(5, 2), F(9, 2), 'gap'),
        (F(2), F(5), 'reached'),
    ],
)
def test_threshold_and_sealed_pair(radius, probe, status, backend):
    model, wet, dry, polygon, owners = _five(radius, probe)
    assert _bound_shore(model, wet, dry, polygon, owners)[17]['status'] == status
    topo, key = _query(model, backend)
    before = topo.to_records()
    faces = topo.get_feature_face_contacts(key)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        result = topo.get_feature_local_beaches(key)
    assert topo.to_records() == before
    for field in (
        'feature_id',
        'component_key',
        'mesh_key',
        'result_key',
        'structure_index',
    ):
        assert result[field] == faces[field]
    assert result['max_cuts'] == 8 and result['length_unit'] == 'nm'
    assert F(result['probe_radius_nm']) == model.probe
    (pid,) = result['shores']
    shore = result['shores'][pid]
    assert shore['polygon_nm'] == faces['pieces'][pid]['polygon_nm']
    assert shore['wet_atom_indices'] == [4, 7, 31, 99]
    assert shore['dry_atom_indices'] == [4, 7, 16, 31]
    (rid,) = faces['region_ids']
    row = shore['regions'][rid]
    assert row['status'] == status
    d2 = ((radius + probe) ** 2 - 25) * _UNIT**2
    if status == 'reached':
        x, q, y = _witness(row, model, wet, dry)
        assert d2 < _squared(x, q)
        assert x[2] > 0 == q[2] > y[2]
        assert 'distance_lower_nm' not in row
    else:
        assert 'center_nm' not in row
        lower = F(row['distance_lower_nm'])
        assert lower**2 <= d2
        assert lower == (
            model.probe * F(65537, 65536) if status == 'gap' else model.probe
        )
        if status == 'threshold':
            limit, v = _points(row, 'limit_nm', 'approach_nm')
            assert limit == (0, 0, model.probe) and not point_is_free(model, limit)
            assert point_is_free(model, v) and contains(wet, v)
    topo.rename_feature(key, 'renamed')
    again = topo.get_feature_local_beaches('renamed', piece_id=pid, region_id=rid)
    assert again['feature_id'] == 'renamed' and again['shores'] == result['shores']


def test_filtering_and_missing_ownership():
    topo, key = _query(_five(F(5, 2), F(7, 2))[0])
    faces = topo.get_feature_face_contacts(key)
    other = next(i for i, p in faces['pieces'].items() if p['kind'] != 'shore')
    for opts in (
        {'max_cuts': True},
        {'max_cuts': -1},
        {'max_cuts': 17},
        {'piece_id': other},
        {'piece_id': False},
        {'region_id': 100},
        {'region_id': False},
        {'piece_id': 100},
    ):
        with pytest.raises(ValueError):
            topo.get_feature_local_beaches(key, **opts)
    with pytest.raises(ValueError):
        topo.get_feature_local_beaches(
            next(f.feature_id for f in topo.values() if f.feature_type == 'mouth')
        )
    node = topo.dfnd.dfn.region_graph['nodes'][0]
    node['witness_nm'] = ['0', '0', '0']
    with pytest.raises(ValueError):
        topo.get_feature_local_beaches(key)
    legacy = _result(1.4, connectivity_policy='local_capacity', dry_adjacency='face')
    with pytest.raises(ValueError, match='shared_faces'):
        legacy.get_feature_local_beaches(next(iter(legacy)))


def test_remote_tip_and_copy_keep_the_local_answer():
    model, wet, dry, _, _ = _five(F(5, 2), F(7, 2), tip=-F(21, 8))
    topo, key = _query(model)
    copy = topo.copy()
    (shore,) = copy.get_feature_local_beaches(key)['shores'].values()
    (hit,) = shore['regions'].values()
    x, _, _ = _witness(hit, model, wet, dry)
    assert x[2] > F(27, 8) * _UNIT
    hit['center_nm'].clear()
    shore['polygon_nm'].clear()
    copy.remove_feature(key)
    with pytest.raises(ValueError):
        copy.get_feature_local_beaches(key)
    (original,) = topo.get_feature_local_beaches(key)['shores'].values()
    assert original['polygon_nm']
    (again,) = original['regions'].values()
    assert _points(again, 'center_nm') == [x]


def test_empty_and_attribution(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    topo = _result(1.4)
    with ackredit.session('local-beaches'):
        for _ in range(2):
            result = topo.get_feature_local_beaches('POC-1')
            assert result['shores'] == {}
            assert result['scientific_attribution']['status'] == 'recorded'
            assert {
                r['context']['method']
                for r in result['scientific_attribution']['references']
            } == {'component_analysis'}
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    result = topo.get_feature_local_beaches('POC-1')
    assert result['shores'] == {}
    assert result['scientific_attribution']['status'] == 'unavailable'
    assert result['source_attribution'] == topo.dfnd.attribution


def test_split_owners_and_cut_exhaustion():
    from topomt.dfnd.core.beach import _decide
    from topomt.dfnd.core.probe_regions import ProbeAtlas
    from topomt.dfnd.core.region_volume import _power_parts

    radii = [F(1, 4)] * 3 + [F(3, 4), F(3, 2), F(3, 2)]
    probe = F(5, 8)
    networks: list[SimpleNamespace] = []
    graph, solid, _ = next(_triangulations('python', radii, probe, networks=networks))
    atlas = ProbeAtlas(networks[0].atom_coords, radii, probe)
    wet, dry = solid[:2]
    a, c, t = (atlas.xyz[i] for i in (0, 2, 4))
    m = (0, 0, 0)
    members = graph['cells'][0]['region_ids']
    parts = list(_power_parts(atlas, wet, graph, members))
    assert len(members) == 2
    for rid in members:
        x, y, _ = map(F, graph['nodes'][rid]['witness_nm'])
        negative, positive = [a, m, t], [m, c, t]
        near, far = (negative, positive) if x + y < 0 else (positive, negative)

        def check(vertices, budget=8):
            return _decide(atlas, wet, dry, vertices, parts, rid, probe, budget)

        assert check([t, c, a])['status'] == 'reached'
        hit = check(near)
        assert hit['status'] == 'reached'
        u, v, w = _points(hit, 'beach_nm')[0]
        assert u == v and u * (x + y) > 0 and w > 0
        assert check(far, 0)['status'] == 'unresolved'
        assert check(far)['status'] == 'gap'


# Independent _bounded_reach results. See the replay in local_beach_existence.md.
_EXPECTED = {
    (
        passage.GROOVE,
        1.4,
    ): '53e2538cf09bb810925fcee59b58de5bea84b55f2999f161abe0edd2360f5143',
    (
        passage.GROOVE,
        2.2,
    ): 'f915389c9cd71939b07549e395ac8f4b39082b43768b9836e41b01f40ba4341a',
    (
        passage.TUBE,
        1.4,
    ): '68d86dc12768358f3db6578e6064a584e572c6a3939c1a731829348bd75da639',
    (
        passage.TUBE,
        1.2,
    ): '6b7753e20c14cb9e8b469f58cc372254367c5fe6df88373ac57e6e27ff11bc96',
}


@pytest.mark.parametrize(
    'case,radius,counts',
    [
        (passage.GROOVE, 1.4, (74, 75, 15, 14)),
        (passage.GROOVE, 2.2, (46, 46, 28, 28)),
        (passage.TUBE, 1.4, (76, 76, 46, 46)),
        (passage.TUBE, 1.2, (83, 83, 41, 41)),
    ],
)
def test_passage_inventory(case, radius, counts):
    model, data, _, _ = passage._receive(case, radius, 'python')
    query = data.dfn.query.replace(dry_adjacency='positive_area')
    raw = data.network.get_topography(query=query, backend='python', workers=1)
    topo = _topography_from_dfnd_result(None, data.network, raw)
    (key,) = [k for k in topo if topo[k].feature_type != 'mouth']
    shores = topo.get_feature_local_beaches(key)['shores']
    by_pair = {
        (s['wet_tetrahedron_id'], s['dry_tetrahedron_id']): s for s in shores.values()
    }
    decisions = {}
    hits = set()
    for row, wet, dry, _, polygon in _shore_inputs(model, topo.dfnd):
        sid = row['dry_interface_id']
        piece = by_pair.pop((row['neighbor_tetrahedron_id'], row['tetrahedron_id']))
        assert set(polygon) == {tuple(map(F, v)) for v in piece['polygon_nm']}
        assert set(row['target_region_ids']) == set(piece['regions'])
        for rid, verdict in piece['regions'].items():
            decisions[sid, rid] = verdict['status']
            if verdict['status'] == 'reached':
                hits.add(sid)
                _witness(verdict, model, wet, dry)
            else:
                assert F(verdict['distance_lower_nm']) > model.probe
    assert not by_pair
    n, pairs, reached, hit_count = counts
    assert (len(shores), len(hits)) == (n, hit_count)
    assert Counter(decisions.values()) == {'reached': reached, 'gap': pairs - reached}
    assert (
        sha256(str(sorted(decisions.items())).encode()).hexdigest()
        == _EXPECTED[case, radius]
    )
    if case == passage.GROOVE and radius == 1.4:
        (original,) = _bounded_reach(model, topo.dfnd, interface_id=17)
        assert decisions[17, 33] == original['status'] == 'reached'
        (pid,) = [i for i, s in shores.items() if len(s['regions']) == 2]
        selected, other = shores[pid]['regions']
        only = topo.get_feature_local_beaches(key, piece_id=pid, region_id=selected)
        assert list(only['shores']) == [pid]
        assert only['shores'][pid]['regions'] == {
            selected: shores[pid]['regions'][selected]
        }
        assert shores[pid]['regions'][other]['status'] == 'reached'
        wrong = next(rid for rid in only['region_ids'] if rid not in (selected, other))
        with pytest.raises(ValueError, match='incident'):
            topo.get_feature_local_beaches(key, piece_id=pid, region_id=wrong)
