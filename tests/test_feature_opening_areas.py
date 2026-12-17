"""Recover each free hull patch exactly once from a registered wet parent."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from types import SimpleNamespace

import pytest

import topomt as tpm
from devtools.benchlab import crossing_area
from devtools.benchlab import opening_shape as study
from devtools.benchlab import wet_feature_baseline as baseline
from devtools.reference_validator.verify._interval import _exact, _pi, _sqrt
from tests.test_feature_face_contacts import _result
from tests.test_opening_shape import ARCHIVES
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd.core.probe_regions import ProbeAtlas

# Sorted (source atoms, witness, lower, upper) from crossing_area on c8a0e40d.
CASES = [
    (
        'separated_gates',
        1.0,
        8,
        1,
        '49dfd7e1ad5dee3f68dcba684846d0de12631131ff58feb55556aa3ba5c2631c',
    ),
    (
        'separated_gates',
        1.4,
        12,
        2,
        'bf968a4cb9a0e7d98a94e17b7f7b34f8e354437a99c493bdbd9e140f35f2e416',
    ),
    (
        'regular_tetrahedron',
        1.2,
        4,
        4,
        'cd46c0975e30ee31552aa618d5186f45465aabddd241567d13be1a8e93489b39',
    ),
    (
        'regular_tetrahedron',
        1.4,
        0,
        0,
        '4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945',
    ),
]


def _sum(pairs):
    lo = hi = F(0)
    for a, b in pairs:
        lo += a
        hi += b
    return lo, hi


def _bounds(record):
    lo, hi = [F(puw.get_value(q, to_unit='nm**2')) for q in record['interval']]
    assert lo <= F(puw.get_value(record['area'], to_unit='nm**2')) <= hi
    assert hi - lo <= F(1, 10**12)
    if record['status'] == 'exact':
        assert lo == hi == 0
    else:
        assert record['status'] == 'bounded' and lo > 0
    return lo, hi


def _overlap(*pairs):
    assert max(lo for lo, _ in pairs) <= min(hi for _, hi in pairs)


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case,radius,npatches,nopen,digest', CASES)
def test_physical_hull_area_survives_registration(
    backend, case, radius, npatches, nopen, digest
):
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        checked = baseline.reference(tpm.systems[case][case + '.pdb'], radius)
        topo = _result(radius, name=case, backend=backend, min_size=0)
    data = topo.dfnd
    graph = data.dfn.region_graph
    baseline._check_model(data, checked.model)
    baseline._incidence(graph, checked)
    reference, _ = crossing_area.inventory(checked.model, graph)
    hull = {p['id']: p for p in graph['patches'] if p['on_hull']}
    expected = {i: (reference[i].lower, reference[i].upper) for i in hull}
    rows = sorted(
        (p['atom_indices'], p['witness_nm'], *map(str, expected[i]))
        for i, p in hull.items()
    )
    assert len(hull) == npatches and sha256(repr(rows).encode()).hexdigest() == digest
    snapshot = topo.to_records()
    seen = set()
    totals = []
    links = {o['id']: o['external_link_key'] for o in graph['openings']}
    for f in topo.values():
        if f.feature_type == 'mouth':
            continue
        result = topo.get_feature_opening_areas(f.feature_id)
        assert result['feature_id'] == f.feature_id
        assert result['feature_type'] == f.feature_type
        assert result['component_key'] == f.component_key
        assert result['result_key'] == data.dfn.parameters['result_key']
        assert result['structure_index'] == 0
        assert (
            F(puw.get_value(result['probe_radius'], to_unit='nm'))
            == checked.model.probe
        )
        contacts = topo.get_feature_face_contacts(f.feature_id)
        assert result['mesh_key'] == contacts['mesh_key']
        passages = {
            hit['patch_ids'][0]: piece['sides'][0]['face_id']
            for piece in contacts['pieces'].values()
            if piece['kind'] == 'wet_hull'
            for hit in piece['passages']
        }
        patches = result['patches']
        assert patches.keys() == passages.keys()
        depth = topo.get_feature_depth_profile(f.feature_id)
        assert result['component_id'] == depth['component_id']
        assert result['openings'].keys() == depth['openings'].keys()
        for oid, op in result['openings'].items():
            assert op['external_link_key'] == links.pop(oid)
            assert all(op[k] == v for k, v in depth['openings'][oid].items())
            assert (op['mouth_id'] is None) == (f.feature_type == 'percolating')
            if op['mouth_id'] is not None:
                assert topo[op['mouth_id']].area is None
            for pid in op['patch_ids']:
                p = patches[pid]
                assert pid not in seen
                seen.add(pid)
                assert p['opening_id'] == oid and p['face_id'] == passages[pid]
                assert p['atom_indices'] == hull[pid]['atom_indices']
                assert p['witness_nm'] == hull[pid]['witness_nm']
                assert [p['region_id']] == hull[pid]['region_ids']
                assert (
                    p['tetrahedron_id']
                    == graph['nodes'][p['region_id']]['tetrahedron_id']
                )
                _overlap(_bounds(p), expected[pid])
            _overlap(
                _bounds(op),
                _sum(expected[i] for i in op['patch_ids']),
                _sum(_bounds(patches[i]) for i in op['patch_ids']),
            )
        assert (result['status'] == 'exact') == (f.feature_type == 'void')
        total = _bounds(result)
        _overlap(
            total,
            _sum(map(_bounds, patches.values())),
            _sum(map(_bounds, result['openings'].values())),
        )
        totals.append(total)
    assert not links and len(graph['openings']) == nopen
    assert seen == hull.keys()
    _overlap(_sum(totals), _sum(expected.values()))
    assert snapshot == topo.to_records()


@pytest.mark.parametrize('case,radius', study.CUTS)
def test_unchanged_well_groove_and_tube_cut_areas(case, radius):
    blob = study.archive(case, radius).read_bytes()
    assert sha256(blob).hexdigest() == ARCHIVES[case, radius]
    frozen = json.loads(gzip.decompress(blob))
    _, topo, source = study.receive(case, radius, 'python')
    assert source == frozen['source'] and frozen['protocol'] == study.PROTOCOL
    for fid, parent in frozen['parents'].items():
        result = topo.get_feature_opening_areas(fid)
        _overlap(_bounds(result), tuple(map(F, parent['hull'])))
        for op in result['openings'].values():
            saved = parent['mouths'][op['mouth_id']]
            _overlap(_bounds(op), tuple(map(F, saved['total'])))
            for pid in op['patch_ids']:
                _overlap(
                    _bounds(result['patches'][pid]),
                    tuple(map(F, saved['patches'][str(pid)])),
                )


def test_units_current_mouth_and_detached_result(monkeypatch):
    from topomt import _ackredit

    topo = _result(1.4)
    original = topo.get_feature_opening_areas('POC-1')
    (op,) = original['openings'].values()
    topo.rename_feature(op['mouth_id'], 'exit')
    topo.rename_feature('POC-1', 'selected')
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        result = topo.get_feature_opening_areas('selected')
        assert _bounds(result) == _bounds(original)
        assert puw.get_value(result['area'], to_unit='angstroms**2') == pytest.approx(
            26.02433771294158
        )
    assert result['source_attribution'] == topo.dfnd.attribution
    assert result['scientific_attribution']['status'] == 'unavailable'
    (renamed,) = result['openings'].values()
    assert renamed['mouth_id'] == 'exit'
    first = renamed['patch_ids'][0]
    renamed['patch_ids'].clear()
    result['patches'][first]['witness_nm'].clear()
    assert topo.get_feature_opening_areas('selected')['patches'] == original['patches']


def test_only_the_completed_area_query_earns_credit():
    ackredit = pytest.importorskip('ackredit')
    topo = _result(1.4)
    with ackredit.session('opening-area'):
        result = topo.get_feature_opening_areas('POC-1')
    assert {
        r['context']['method'] for r in tpm.get_attribution(result)['references']
    } == {'component_analysis'}


def test_inconsistent_support_cannot_manufacture_an_enclosed_zero():
    topo = _result(1.4)
    with pytest.raises(ValueError):
        topo.get_feature_opening_areas('MOU-1')
    with pytest.raises(ValueError, match='shared_faces'):
        other = _result(
            1.4,
            name='regular_tetrahedron',
            connectivity_policy='local_capacity',
            dry_adjacency='face',
        )
        other.get_feature_opening_areas(next(iter(other)))
    patches = topo.dfnd.dfn.region_graph['patches']
    a, b = [p for p in patches if p['atom_indices'] == [0, 2, 4]]
    assert a['atom_indices'] == b['atom_indices']
    a['witness_nm'], b['witness_nm'] = b['witness_nm'], a['witness_nm']
    with pytest.raises(ValueError, match='witness'):
        topo.get_feature_opening_areas('POC-1')
    topo = _result(1.0, name='regular_tetrahedron')
    graph = topo.dfnd.dfn.region_graph
    graph['openings'].clear()
    graph['components'][0]['opening_ids'].clear()
    with pytest.raises(ValueError):
        topo.get_feature_opening_areas(next(iter(topo)))
    graph['patches'].clear()
    for node in graph['nodes']:
        node['patch_ids'].clear()
    with pytest.raises(ValueError, match='Incomplete DFND hull patch'):
        topo.get_feature_opening_areas(next(iter(topo)))


def test_unpaired_triangles_on_an_internal_seam_are_not_hull_faces():
    from tests.test_dfnd_contact_controls import _triangulations
    from topomt.dfnd.face_contacts import _solid_cells
    from topomt.dfnd.opening_areas import _exterior_faces, _measure_patches

    networks: list[SimpleNamespace] = []
    totals = []
    for graph, solid, crossed in _triangulations(
        'python', [1] * 6, F(1, 4), networks=networks
    ):
        network = networks[-1]
        atlas = ProbeAtlas(network.atom_coords, network.atom_radii, F(1, 4))
        _, (hull, overlaps) = _solid_cells(network, atlas, graph)
        assert bool(overlaps) == crossed
        faces = list(_exterior_faces(network, atlas, graph, range(len(solid))))
        assert len(faces) == 8
        assert {face for tid, ids, k, face in faces} == set(hull)
        areas: dict[int, tuple[F, F]] = {}
        for comp in graph['components']:
            records, bounds = _measure_patches(network, atlas, graph, comp)
            assert not areas.keys() & records.keys()
            areas.update(bounds)
        assert areas.keys() == {p['id'] for p in graph['patches'] if p['on_hull']}
        totals.append(_sum(areas.values()))
    assert totals[0][0] > 0
    _overlap(*totals)


def test_nonsorted_source_ids_keep_the_same_openings():
    from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
    from topomt.dfnd.api import _topography_from_dfnd_result

    ids = [25, 4, 31, 7]
    net = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)], 'nm'),
        puw.quantity([1 / 8] * 4, 'nm'),
        atom_indices=ids,
    )
    query = DFNDQuery(probe_radius=1 / 8, connectivity_policy='shared_faces')
    raw = net.get_topography(query=query, backend='python', min_size=0)
    topo = _topography_from_dfnd_result(None, net, raw)
    (key,) = [f.feature_id for f in topo.values() if f.feature_type != 'mouth']
    result = topo.get_feature_opening_areas(key)
    (op,) = result['openings'].values()
    assert op['atom_indices'] == sorted(ids)
    assert len(result['patches']) == 4
    # Four equal equilateral faces of side sqrt(8), each losing three sectors.
    expected = (_exact(2) * _sqrt(F(3), 256) - _pi(100) * _exact(F(1, 32))) * _exact(4)
    lo, hi = _bounds(result)
    assert lo <= expected.lower <= expected.upper <= hi


@pytest.mark.parametrize(
    'height, disk', [(F(3, 8), F(1, 2)), (F(5, 8), F(0)), (F(1), F(0))]
)
def test_nonlocal_ball_cuts_a_disk_in_the_hull_triangle(height, disk):
    from topomt.dfnd.core.opening_area import _patch_areas

    # Three disjoint corner sectors, plus the intersection with a fourth ball.
    atlas = ProbeAtlas(
        [(0, 0, 0), (4, 0, 0), (0, 4, 0), (1, 1, height)],
        [F(1, 8)] * 3 + [F(1, 2)],
        F(1, 8),
    )
    face = (0, 1, 2)
    (pair,) = _patch_areas(atlas, face, atlas.support(face)).values()
    expected = _exact(8) - _pi(100) * _exact(F(1, 32) + disk**2)
    assert pair[0] <= expected.lower <= expected.upper <= pair[1]
    assert pair[1] - pair[0] < F(1, 10**12)


def test_disk_tangent_to_opposite_edge_keeps_two_patches():
    from topomt.dfnd.core.opening_area import _patch_areas

    atlas = ProbeAtlas(
        [(0, 0, 0), (1, -1, 0), (1, 1, 0)], [F(15, 16), F(1, 16), F(1, 16)], F(1, 16)
    )
    face = (0, 1, 2)
    parts = _patch_areas(atlas, face, atlas.support(face))
    assert len(parts) == 2
    each = (_exact(1) - _pi(100) * _exact(F(65, 256))) / _exact(2)
    for lo, hi in parts.values():
        assert lo <= each.lower <= each.upper <= hi


def test_uncertain_positive_area_has_no_point_estimate():
    from topomt.dfnd.opening_areas import _measurement

    for bounds in [(F(0), F(1, 2**192)), (F(1), F(2))]:
        row = _measurement(bounds)
        assert row['status'] == 'unresolved' and row['area'] is None
        assert row['interval'] is not None
