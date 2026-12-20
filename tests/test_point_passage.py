"""Fixed-endpoint passage on the lattice, side arms and paired chambers."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise

import numpy as np
import pytest
from scipy.sparse.csgraph import shortest_path

import topomt as tpm
from devtools.benchlab import lattice_lanes as lanes
from devtools.benchlab import side_arm_reference as arms
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.catalog_topology import PDBS, read_reference
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.reference_validator.model import decode_point
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from tests.test_feature_face_contacts import _result
from tests.test_probe_access_profile import _point, _tetra
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd.api import _topography_from_dfnd_result


def _position(xyz):
    return puw.quantity(list(map(F, xyz)), 'nm')


def _section(topo):
    """Use all overlaps on x=0, including both sides of a seam."""
    view = topo.get_feature_face_contacts('PRC-1')
    groups: dict[str, list[dict]] = {lane: [] for lane in lanes.LANES}
    half = {}
    for tid, cell in view['cells'].items():
        xs = [topo.dfnd.network.atom_coords[i][0] for i in cell['atom_indices']]
        assert (min(xs) == 0) != (max(xs) == 0)
        for rid in cell['region_ids']:
            half[rid] = min(xs) == 0
    for piece in view['pieces'].values():
        poly = [tuple(map(F, v)) for v in piece['polygon_nm']]
        central = all(v[0] == 0 for v in poly)
        for crossing in piece['passages']:
            if crossing['opening_id'] is not None:
                assert not central
                continue
            a, b = crossing['region_ids']
            assert (half[a] != half[b]) == central
            if central:
                (name,) = [
                    k
                    for k, (y, z) in lanes.LANES.items()
                    if all(p[1] * y >= 0 and p[2] * z >= 0 for p in poly)
                ]
                groups[name].append(crossing)
    assert all(groups.values())
    return groups


def _patches(group):
    return {pid for c in group for pid in c['patch_ids']}


def _check_route(topo, view, closed):
    graph = topo.dfnd.dfn.region_graph
    path = view['route']['region_ids']
    assert path[0] in view['start']['region_ids']
    assert path[-1] in view['end']['region_ids']
    assert len(path) == len(set(path))
    assert not closed.intersection(_patches(view['route']['crossings']))
    for a, b, c in zip(path[:-1], path[1:], view['route']['crossings'], strict=True):
        assert set(c['region_ids']) == {a, b}
        if c['seam_id'] is None:
            (pid,) = c['patch_ids']
            record = graph['patches'][pid]
            assert not record['on_hull']
        else:
            record = graph['seams'][c['seam_id']]
            assert set(record['patch_ids']) == set(c['patch_ids'])
        assert set(record['region_ids']) == {a, b}


def _check_distance(topo, view):
    """Reconstruct the trial independently from raw incidences."""
    graph = topo.dfnd.dfn.region_graph
    n = len(graph['nodes'])
    matrix = np.zeros((n, n))
    closed = set(view['blocked_patch_ids'])
    for patch in graph['patches']:
        if len(patch['region_ids']) == 2 and patch['id'] not in closed:
            i, j = patch['region_ids']
            matrix[i, j] = matrix[j, i] = 1
    for seam in graph['seams']:
        if seam['id'] not in view['blocked_seam_ids'] and closed.isdisjoint(
            seam['patch_ids']
        ):
            i, j = seam['region_ids']
            matrix[i, j] = matrix[j, i] = 1
    distances = shortest_path(matrix, unweighted=True)
    start, end = (view[name]['region_ids'] for name in ('start', 'end'))
    for ids, name in ((start, 'from_start'), (end, 'from_end')):
        best = distances[ids].min(axis=0)
        assert np.flatnonzero(np.isfinite(best)).tolist() == view[name]['region_ids']
    d = distances[np.ix_(start, end)].min()
    if view['route'] is None:
        assert np.isinf(d)
    else:
        assert len(view['route']['crossings']) == d


def _frozen():
    raw = (lanes.CASE / 'lanes_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '199c34fed82d405d949f1f4e2a28da80d50a65715057b257eba4d9b263a1f2f3'
    )
    return json.loads(gzip.decompress(raw))


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_every_lattice_closure_against_fixed_endpoint_witnesses(backend):
    saved = _frozen()
    model = lanes.model_at(3)
    assert saved['model'] == model.digest
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    initial = topo.to_records()
    section = _section(topo)
    a, b = (_position([x, lanes.B, lanes.B]) for x in (-lanes.D, lanes.D))
    original = topo.get_point_passage(a, b, backend=backend)
    assert original['status'] == 'connected'
    assert original['start']['feature_id'] == original['end']['feature_id'] == 'PRC-1'
    assert original['start']['component_key'] == original['end']['component_key']
    assert original['start']['hull'] == original['end']['hull'] == 'boundary'
    assert (
        len(original['start']['region_ids']) == len(original['end']['region_ids']) == 2
    )
    assert len(original['from_start']['opening_ids']) == 24
    for name, lane in saved['lanes'].items():
        points = [tuple(map(F, p)) for p in lane['metrics']['points_nm']]
        assert points[0] == (-lanes.D, lanes.B, lanes.B)
        assert points[-1] == (lanes.D, lanes.B, lanes.B)
        assert all(segment_is_free(model, p, q) for p, q in zip(points, points[1:]))
        assert [v['bin'] for v in lane['visits']] == ['left', name, 'right']
    assert len({tuple(row['closed']) for row in saved['cuts']}) == 16
    for row in saved['cuts']:
        closed = set(row['closed'])
        blocked = set().union(*(_patches(section[k]) for k in closed))
        view = topo.get_point_passage(a, b, blocked_patch_ids=blocked, backend=backend)
        reverse = topo.get_point_passage(
            b, a, blocked_patch_ids=blocked, backend=backend
        )
        assert view['original_route'] == original['route']
        assert view['status'] == reverse['status']
        assert view['from_start'] == reverse['from_end']
        assert view['from_end'] == reverse['from_start']
        assert view['blocked_patch_ids'] == sorted(blocked)
        _check_distance(topo, view)
        if row['separates']:
            assert closed == set(lanes.LANES)
            assert view['status'] == 'cut' and view['route'] is None
            assert not row['bypasses']
            assert (
                len(view['from_start']['opening_ids'])
                == len(view['from_end']['opening_ids'])
                == 12
            )
            assert set(view['from_start']['opening_ids']).isdisjoint(
                view['from_end']['opening_ids']
            )
            assert len(view['restoring_crossings']) == sum(map(len, section.values()))
        else:
            assert view['status'] == 'connected' and not view['restoring_crossings']
            assert set(row['bypasses']) == section.keys() - closed
            _check_route(topo, view, blocked)
            _check_route(topo, reverse, blocked)
            used = _patches(view['route']['crossings'])
            crossed = {k for k, v in section.items() if used & _patches(v)}
            assert crossed and crossed <= set(row['bypasses'])
    assert topo.to_records() == initial
    assert topo.get_point_passage(a, b, backend=backend)['route'] == original['route']


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_one_original_opening_can_retain_distinct_patches_on_both_sides(backend):
    topo = _topography_from_dfnd_result(
        None, *native_result(lanes.model_at(1), backend=backend)
    )
    a, b = (_position([x, lanes.B, lanes.B]) for x in (-lanes.D, lanes.D))
    closed = set().union(*(_patches(v) for v in _section(topo).values()))
    trial = topo.get_point_passage(a, b, blocked_patch_ids=closed, backend=backend)
    assert trial['status'] == 'cut'
    _check_distance(topo, trial)
    (oid,) = trial['start']['openings']
    left, right = (trial[k]['patches_by_opening'] for k in ('from_start', 'from_end'))
    assert left.keys() == right.keys() == {oid}
    assert set(left[oid]).isdisjoint(right[oid])
    assert set(left[oid]) | set(right[oid]) == set(
        trial['start']['openings'][oid]['patch_ids']
    )


def test_single_seam_and_whole_patch_are_different_cuts():
    topo = _topography_from_dfnd_result(
        None, *native_result(lanes.model_at(3), backend='python')
    )
    groups = _section(topo)
    lane = next(
        k for k, v in groups.items() if all(c['seam_id'] is not None for c in v)
    )
    other = set().union(*(_patches(v) for k, v in groups.items() if k != lane))
    seams = {c['seam_id'] for c in groups[lane]}
    assert len(seams) > 1
    a, b = (_position([x, lanes.B, lanes.B]) for x in (-lanes.D, lanes.D))
    pid = groups[lane][0]['patch_ids'][0]
    covered = {c['seam_id'] for c in groups[lane] if pid in c['patch_ids']}
    assert len(covered) > 1
    whole = topo.get_point_passage(a, b, blocked_patch_ids=[pid])
    assert {c['seam_id'] for c in whole['removed_crossings']} == covered
    single = topo.get_point_passage(a, b, blocked_seam_ids=[min(covered)])
    assert len(single['removed_crossings']) == 1
    for sid in seams:
        trial = topo.get_point_passage(
            a,
            b,
            blocked_patch_ids=other,
            blocked_seam_ids=seams - {sid},
        )
        assert trial['status'] == 'connected'
        _check_distance(topo, trial)
        assert sid in {c['seam_id'] for c in trial['route']['crossings']}
        assert not (seams - {sid}) & {c['seam_id'] for c in trial['route']['crossings']}


def test_separate_components_cannot_use_the_ocean_as_a_shortcut():
    topo = _result(1.4)
    a, b = (puw.quantity([x, 0, 1], 'angstroms') for x in (-4, 4))
    result = topo.get_point_passage(a, b)
    assert result['status'] == 'separate'
    assert result['route'] is result['original_route'] is None
    assert result['start']['access'] == result['end']['access'] == 'open'
    assert result['start']['feature_id'] != result['end']['feature_id']
    with pytest.raises(ValueError, match='common'):
        topo.get_point_passage(a, b, blocked_patch_ids=[0])


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_pair_of_free_centers_separates_when_the_dumbbell_throat_closes(backend):
    case = 'asymmetric_dumbbell'
    reference = read_reference(case)
    labels = ('large_chamber', 'small_chamber')
    name = ' to '.join(labels)
    low, high = reference['profiles']
    centers = [decode_point(low['named_points'][label]['point']) for label in labels]
    a, b = map(_position, centers)
    for record, status in ((low, 'connected'), (high, 'separate')):
        model = catalog_hull_model(PDBS[case], reference, record)
        assert record['anchor_connections'][name] == (status == 'connected')
        assert all(point_is_free(model, center) for center in centers)
        assert centers == [
            decode_point(record['named_points'][label]['point']) for label in labels
        ]
        if status == 'connected':
            path = list(map(decode_point, record['checked_paths'][name]['points_nm']))
            assert [path[0], path[-1]] == centers
            assert all(segment_is_free(model, p, q) for p, q in pairwise(path))
        topo = tpm.get_topography(
            str(PDBS[case]),
            method='dfnd',
            probe_radius=puw.quantity(float(model.probe), 'nm'),
            connectivity_policy='shared_faces',
            min_size=0,
            backend=backend,
            workers=1,
        )
        _check_model(topo.dfnd, model)
        result = topo.get_point_passage(a, b, backend=backend)
        assert result['status'] == status
        assert (result['route'] is not None) == record['anchor_connections'][name]
        left, right = result['start'], result['end']
        assert left['access'] == right['access'] == 'enclosed'
        assert left['feature_type'] == right['feature_type'] == 'void'
        assert (left['feature_id'] == right['feature_id']) == (status == 'connected')


def _touches_direct_section(vertices, spacing):
    """The lowest y on the plane occurs on a vertex or a crossing edge."""
    ys = [y for x, y, _ in vertices if x == 0]
    for a, b in combinations(sorted(vertices), 2):
        if a[0] < 0 < b[0]:
            ys.append((b[0] * a[1] - a[0] * b[1]) / (b[0] - a[0]))
    # A complete column of expanded atoms covers d/2 <= y <= d at x=0.
    return any(y < spacing / 2 for y in ys)


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('state', arms.STATES)
def test_only_a_returning_side_arm_can_bypass_the_direct_section(state, backend):
    model, cfg, _ = arms.fixture(state)
    d = F(cfg['spacing_nm'])
    atoms = {a.source_id: a.center for a in model.atoms}
    assert all((0, d, z) in atoms.values() for z in (-d, 0, d))
    assert cfg['half_grid'][2] == 1
    assert all((a.radius + model.probe) ** 2 > d**2 / 2 for a in model.atoms)
    gates = arms._section(model, cfg, d)['windows']
    bypass = gates == ['left', 'right']
    assert bypass == (state == 'rejoined')
    west, east = (cfg['anchors'][s] for s in ('west', 'east'))

    def xyz(site):
        return tuple(v * d for v in site)

    for name, expected in (('direct_path', True), ('side_path', bypass)):
        points = [west, *cfg[name], east]
        assert (
            all(segment_is_free(model, xyz(a), xyz(b)) for a, b in pairwise(points))
            == expected
        )

    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    graph = topo.dfnd.dfn.region_graph
    start, end = _position(xyz(west)), _position(xyz(east))
    before = topo.get_point_passage(start, end, backend=backend)
    assert before['status'] == 'connected'
    owner = graph['components'][before['start']['component_id'] - 1]
    forbidden = set()
    for cell in graph['cells']:
        if _touches_direct_section([atoms[i] for i in cell['atom_indices']], d):
            forbidden.update(set(owner['region_ids']).intersection(cell['region_ids']))
    assert forbidden
    assert all(forbidden.isdisjoint(before[k]['region_ids']) for k in ('start', 'end'))
    blocked = {
        p['id']
        for p in graph['patches']
        if not p['on_hull'] and forbidden.intersection(p['region_ids'])
    }
    trial = topo.get_point_passage(
        start, end, blocked_patch_ids=blocked, backend=backend
    )
    _check_distance(topo, trial)
    assert trial['original_route'] == before['route']
    assert trial['status'] == ('connected' if bypass else 'cut')
    if bypass:
        _check_route(topo, trial, blocked)
        assert forbidden.isdisjoint(trial['route']['region_ids'])
    else:
        assert trial['route'] is None
        assert set(trial['from_start']['opening_ids']).isdisjoint(
            trial['from_end']['opening_ids']
        )
    assert (
        topo.get_point_passage(start, end, backend=backend)['route'] == before['route']
    )


def test_zero_hops_invalid_inputs_and_unknown_support(monkeypatch):
    topo = _tetra()
    a, b = _point(1), _point(0.625)
    result = topo.get_point_passage(a, b)
    assert result['status'] == 'connected'
    assert len(result['route']['region_ids']) == 1
    assert result['route']['crossings'] == []
    for x, access in [(0.5, 'excluded'), (3, 'outside')]:
        view = topo.get_point_passage(a, _point(x))
        assert view['status'] == 'unassigned' and view['end']['access'] == access
        assert view['route'] is None
    for key, bad in [
        ('start', [1, 2, 3]),
        ('end', puw.quantity([1, 1, 1], 'ps')),
        ('backend', 'gpu'),
        ('blocked_patch_ids', [True]),
        ('blocked_seam_ids', [-1]),
    ]:
        with pytest.raises(ArgumentError):
            topo.get_point_passage(**dict({'start': a, 'end': b}, **{key: bad}))
    with pytest.raises(ValueError, match='shared_faces'):
        tpm.Topography().get_point_passage(a, b)
    for kwargs in (
        {'blocked_patch_ids': [0]},
        {'blocked_seam_ids': [99]},
        {'blocked_patch_ids': [999]},
    ):
        with pytest.raises(ValueError):
            topo.get_point_passage(a, b, **kwargs)
    monkeypatch.setitem(topo.dfnd.dfn.region_graph['cells'][0], 'region_ids', [])
    missing = topo.get_point_passage(a, b)
    assert (
        missing['status'] == 'unassigned' and missing['start']['access'] == 'unresolved'
    )


def test_serial_cuts_on_hidden_parent_and_endpoint_on_the_cut():
    topo = _result(1.4, min_size=500)
    graph = topo.dfnd.dfn.region_graph
    comp = graph['components'][0]
    edges = [
        p
        for p in graph['patches']
        if not p['on_hull'] and set(p['region_ids']) <= set(comp['region_ids'])
    ]
    assert len(edges) == 2
    ends = set(edges[0]['region_ids']) ^ set(edges[1]['region_ids'])
    a, b = (_position(graph['nodes'][i]['witness_nm']) for i in sorted(ends))
    original = topo.get_point_passage(a, b)
    assert original['start']['reporting'] == 'below_min_size'
    assert original['start']['feature_id'] is None
    assert original['status'] == 'connected'
    ids = [e['id'] for e in edges]
    cut = topo.get_point_passage(a, b, blocked_patch_ids=ids)
    assert cut['status'] == 'cut'
    assert not cut['restoring_crossings']
    partial = topo.get_point_passage(a, b, blocked_patch_ids=ids[:1])
    assert len(partial['restoring_crossings']) == 1
    with pytest.raises(ValueError, match='endpoint'):
        topo.get_point_passage(
            a, _position(edges[0]['witness_nm']), blocked_patch_ids=ids
        )
    other = next(
        p['id'] for p in graph['patches'] if not p['on_hull'] and p['id'] not in ids
    )
    with pytest.raises(ValueError, match='component'):
        topo.get_point_passage(a, b, blocked_patch_ids=[other])


def test_void_and_attribution_without_rebuilding(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    model = lanes.model_at(4)
    topo = _topography_from_dfnd_result(None, *native_result(model, backend='python'))

    def rebuild(*args, **kwargs):
        pytest.fail('Unexpected DFND query')

    monkeypatch.setattr(type(topo.dfnd.network), 'get_topography', rebuild)
    a, b = _position([lanes.B] * 3), _position([lanes.B, lanes.B, F(15, 64)])
    with ackredit.session('point-passage'):
        for _ in range(2):
            view = topo.get_point_passage(a, b)
            assert view['status'] == 'connected'
            assert view['start']['access'] == view['end']['access'] == 'enclosed'
            assert not view['from_start']['opening_ids']
            assert view['source_attribution'] == topo.dfnd.attribution
            assert {'dfnd', 'component_analysis'} <= {
                r['context']['method'] for r in tpm.get_attribution(view)['references']
            }
            view['route']['region_ids'].clear()
            assert view['original_route']['region_ids']
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    after = topo.get_point_passage(a, b)
    assert after['scientific_attribution']['status'] == 'unavailable'
    assert after['route']['region_ids']
