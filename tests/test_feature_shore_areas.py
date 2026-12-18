"""Quantitative reach on a single selected wet–dry interface."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import passage_banks as passage
from devtools.benchlab.shore_reach import _shore_inputs
from devtools.reference_validator.verify._interval import _exact, _pi, _sqrt
from tests.test_component_shore_reach import _asymmetric, _query
from tests.test_dfnd_contact_controls import _FIVE, _PYRAMIDS, _UNIT
from tests.test_feature_shore_reach import _capture, _parents
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends


def _area(quantity):
    return F(puw.get_value(quantity, to_unit='nm**2'))


def _interval(record):
    return tuple(map(_area, record['interval']))


def _target(topo, fid, atoms=None):
    return next(
        pid
        for pid, p in topo.get_feature_face_contacts(fid)['pieces'].items()
        if p['kind'] == 'shore'
        and (atoms is None or p['sides'][0]['atom_indices'] == atoms)
    )


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_only_remote_coverage_and_precision(backend):
    _, data = _asymmetric()
    topo = _capture(data, backend)
    (fid,) = _parents(topo)
    pid = _target(topo, fid, [0, 2, 4])
    before = topo.to_records()
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        row = topo.get_feature_shore_areas(
            fid, piece_id=pid, max_width=puw.quantity(0.0, 'angstroms**2')
        )
    assert row['piece_id'] == pid and row['feature_id'] == fid
    assert row['source_attribution'] == topo.dfnd.attribution
    assert _interval(row['total']) == (2, 2)
    assert row['local']['status'] == row['overlap']['status'] == 'exact'
    assert _area(row['local']['area']) == _area(row['overlap']['area']) == 0
    assert _interval(row['remote']) == _interval(row['union'])
    lo, hi = _interval(row['union'])
    assert 0 < lo < hi <= 2
    assert row['union']['status'] == 'unresolved' and row['union']['area'] is None
    assert set(row['sources']) == set(row['region_ids'])
    assert set(row['local_region_ids']) < set(row['region_ids'])
    assert before == topo.to_records()
    request = puw.quantity(200.0, 'angstroms**2')
    ok = topo.get_feature_shore_areas(fid, piece_id=pid, max_width=request)
    assert ok['union']['status'] == 'bounded'
    assert _area(ok['max_width']) == pytest.approx(2.0)
    assert lo <= _area(ok['union']['area']) <= hi
    _, data = _asymmetric(F(1, 16))
    small = _capture(data, backend)
    (fid,) = _parents(small)
    pid = _target(small, fid, [0, 2, 4])
    gap = small.get_feature_shore_areas(fid, piece_id=pid)
    assert _interval(gap['union']) == (0, 0)


def test_single_carrier_inputs_and_credit(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    _, data = _query(_FIVE, [2 * _UNIT] * 5, 5 * _UNIT, (1, 0))
    topo = _capture(data)
    (fid,) = _parents(topo)
    pid = _target(topo, fid)
    for options in (
        {'piece_id': False},
        {'piece_id': None},
        {'depth': -1},
        {'depth': 19},
        {'source_depth': True},
        {'source_depth': 7},
        {'max_width': 0.1},
        {'max_width': puw.quantity([1.0], 'nm**2')},
        {'max_width': puw.quantity(1.0, 'nm')},
        {'max_width': puw.quantity(-1.0, 'nm**2')},
        {'max_width': puw.quantity(float('nan'), 'nm**2')},
    ):
        with pytest.raises(ArgumentError):
            topo.get_feature_shore_areas(fid, **{'piece_id': pid, **options})
    with pytest.raises(ValueError):
        topo.get_feature_shore_areas(fid, piece_id=5000)
    with ackredit.session('shore-areas'):
        for _ in range(2):
            row = topo.get_feature_shore_areas(fid, piece_id=pid, depth=6)
            assert {
                ref['context']['method']
                for ref in row['scientific_attribution']['references']
            } == {'component_analysis'}
            assert row['local_region_ids'] == row['region_ids']
            assert _interval(row['remote']) == _interval(row['overlap']) == (0, 0)
            assert _interval(row['local']) == _interval(row['union'])
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    absent = topo.get_feature_shore_areas(fid, piece_id=pid, depth=6)
    assert absent['scientific_attribution']['status'] == 'unavailable'
    assert _interval(row['union']) == _interval(absent['union'])


def test_parents_sharing_carriers_keep_separate_sweeps():
    xyz = list(_PYRAMIDS)
    h = F(63, 64)
    xyz[0], xyz[2] = (-h, -h, 0), (h, h, 0)
    _, data = _query(xyz, [F(1, 4)] * 3 + [F(3, 4), F(3, 2), F(3, 2)], F(5, 8), (2, 2))
    topo = _capture(data)
    a, b = _parents(topo)
    pid = _target(topo, a)
    left, right = [
        topo.get_feature_shore_areas(key, piece_id=pid, depth=9, source_depth=1)
        for key in (a, b)
    ]
    assert set(left['sources']).isdisjoint(right['sources'])
    assert left['polygon_nm'] == right['polygon_nm']
    for row in (left, right):
        assert len(row['local_region_ids']) == 1 and len(row['region_ids']) == 2
        assert _interval(row['union'])[0] > 0


@pytest.mark.parametrize(
    'case,radius,sid,bounds',
    [
        (
            passage.GROOVE,
            2.2,
            3,
            [
                (12, (0.079497, 0.083552), (0.068950, 0.071456)),
                (14, (0.080189, 0.082818), (0.069724, 0.070953)),
            ],
        ),
        (passage.TUBE, 1.4, 1, [(12, (0.021907, 0.024781), (0.021907, 0.024781))]),
    ],
)
def test_frozen_shores(case, radius, sid, bounds):
    model, data, _, _ = passage._receive(case, radius, 'python')
    topo = _capture(data)
    (fid,) = _parents(topo)
    entry, _, _, _, poly = next(
        item
        for item in _shore_inputs(model, topo.dfnd)
        if item[0]['dry_interface_id'] == sid
    )
    wet, dry = entry['neighbor_tetrahedron_id'], entry['tetrahedron_id']
    (pid,) = [
        i
        for i, p in topo.get_feature_face_contacts(fid)['pieces'].items()
        if p['kind'] == 'shore'
        and {s['tetrahedron_id'] for s in p['sides']} == {wet, dry}
        and {tuple(map(F, q)) for q in p['polygon_nm']} == set(poly)
    ]
    previous: dict[str, tuple[F, F]] = {}
    for depth, union, overlap in bounds:
        row = topo.get_feature_shore_areas(fid, piece_id=pid, depth=depth)
        assert (row['wet_tetrahedron_id'], row['dry_tetrahedron_id']) == (wet, dry)
        assert {tuple(map(F, q)) for q in row['polygon_nm']} == set(poly)
        for name, (a, b) in [('union', union), ('overlap', overlap)]:
            lo, hi = _interval(row[name])
            assert a <= lo <= hi <= b
            assert row[name]['status'] == 'bounded' and row[name]['area'] is None
        for name in ('local', 'remote', 'union', 'overlap'):
            lo, hi = _interval(row[name])
            if name in previous:
                assert previous[name][0] <= lo <= hi <= previous[name][1]
            previous[name] = (lo, hi)
        assert previous['local'][0] + previous['remote'][0] > previous['union'][1]
        if case == passage.GROOVE:
            assert (
                previous['local'][0] + previous['remote'][0]
                > _interval(row['total'])[1]
            )
    if case == passage.GROOVE:
        refined = topo.get_feature_shore_areas(
            fid,
            piece_id=pid,
            depth=14,
            source_depth=2,
            max_width=puw.quantity(0.15, 'angstroms**2'),
        )
        for name, (lo, hi) in previous.items():
            a, b = _interval(refined[name])
            assert lo <= a <= b <= hi
            assert refined[name]['status'] == 'bounded'
            assert a <= _area(refined[name]['area']) <= b
        a, b = _interval(refined['union'])
        assert 0.080238 <= a <= b <= 0.081648


def _ball(x, y, z):
    from topomt.dfnd.core.body_sweep import _Cloud
    from topomt.dfnd.core.shore_reach import _projectable

    points = _projectable([(x, y, z)])
    return _Cloud(points, points)


@pytest.mark.parametrize('x,z', [(1, 0), (2, 0), (3, 0), (0, F(3, 5))])
def test_plane_disks_and_reversed_order(x, z):
    from topomt.dfnd.core.shore_area import _integrate

    square = [(-1, -1, 0), (4, -1, 0), (4, 1, 0), (-1, 1, 0)]
    groups = ((_ball(0, 0, 0),) * 2, (_ball(x, 0, z),))
    pi = _pi(24)
    remote = pi * _exact(1 - z**2)
    lens = remote if not x else _exact(0)
    if x == 1:
        lens = pi * _exact(F(2, 3)) - _sqrt(F(3), 80) * _exact(F(1, 2))
    expected = dict(
        local=pi,
        remote=remote,
        union=pi + remote - lens,
        overlap=lens,
        local_only=pi - lens,
        remote_only=remote - lens if x else _exact(0),
        total=_exact(10),
    )
    fine = _integrate(square, F(1), groups, 14)
    assert fine == _integrate(square[::-1], F(1), groups, 14)
    coarse = _integrate(square, F(1), groups, 8)
    for key, area in expected.items():
        lo, hi = fine[key]
        assert coarse[key][0] <= lo <= area.lower <= area.upper <= hi <= coarse[key][1]
        assert hi - lo < 0.65
    if x == 3:
        assert fine['overlap'] == (0, 0)
    left, right = [
        _integrate(tri, F(1), groups, 10)
        for tri in (square[:3], square[2:] + square[:1])
    ]
    assert left['union'][0] + right['union'][0] <= expected['union'].lower
    assert left['union'][1] + right['union'][1] >= expected['union'].upper


def test_different_centers_covering_the_corners_are_insufficient():
    from topomt.dfnd.core.shore_area import _integrate

    triangle = [(0, 0, 0), (4, 0, 0), (0, 4, 0)]
    groups = (tuple(_ball(*p) for p in triangle), ())
    coarse = _integrate(triangle, F(1), groups, 0)
    assert coarse['union'] == (0, 8)
    fine = _integrate(triangle, F(1), groups, 10)
    # Sectors at all three vertices span pi radians in total.
    area = _pi(24) * _exact(F(1, 2))
    assert 0 < fine['union'][0] <= area.lower < area.upper <= fine['union'][1] < 8


def _facets(vertices):
    from topomt.dfnd.core.probe_regions import _cap

    for axis in range(3):
        normal = tuple(int(i == axis) for i in range(3))
        for edge in {p[axis] for p in vertices}:
            yield None, _cap([x for x in vertices if x[axis] == edge], normal)


def test_refine_source_on_octant():
    from itertools import product

    from topomt.dfnd.core.body_sweep import _source
    from topomt.dfnd.core.probe_regions import ProbeAtlas
    from topomt.dfnd.core.shore_area import _integrate

    # Atlas units are half nanometers. The unreachable part of z=0
    # inside the square is a quarter disk of radius two atlas units.
    atlas = ProbeAtlas([(0, 0, 0)], [1], F(1, 2))
    vertices = list(product((0, 4), repeat=3))
    labels = {x: 7 for x in vertices if x != (0, 0, 0)}
    facets = list(_facets(vertices))
    square = [(0, 0, 0), (4, 0, 0), (4, 4, 0), (0, 4, 0)]
    prev = (F(0), F(16))
    exact = _exact(16) - _pi(24)
    for level in (0, 3, 6):
        cloud = _source(
            atlas, (0, vertices, facets, labels, ()), 7, square, F(1), level
        )
        assert cloud is not None
        area = _integrate(square, F(1), ((cloud,), ()), 9)
        lo, hi = area['union']
        assert prev[0] <= lo <= exact.lower < exact.upper <= hi <= prev[1]
        assert hi - lo < prev[1] - prev[0]
        prev = lo, hi
    assert hi - lo < F(1)


def test_threshold_gives_exact_zero_even_with_coarse_triangles():
    from tests.test_feature_local_beaches import _query as local_query
    from tests.test_shore_bounds import _five

    model, *_ = _five(F(5, 2), F(15, 4))
    topo, key = local_query(model, 'python')
    row = topo.get_feature_shore_areas(key, piece_id=_target(topo, key), depth=0)
    assert row['union']['status'] == 'exact'
    assert _interval(row['union']) == (0, 0)


def test_refinement_does_not_bridge_a_blocking_atom():
    from itertools import product

    from topomt.dfnd.core.body_sweep import _source
    from topomt.dfnd.core.probe_regions import ProbeAtlas
    from topomt.dfnd.core.shore_area import _integrate

    atlas = ProbeAtlas([(0, 0, 0)], [1], F(1, 2))
    vertices = list(product((-4, 4), (-1, 1), (-1, 1)))
    labels = {p: (1 if p[0] > 0 else -1) for p in vertices}
    facets = list(_facets(vertices))
    polygon = [(-4, -1, 0), (4, -1, 0), (4, 1, 0), (-4, 1, 0)]
    left, right = (
        _source(atlas, (0, vertices, facets, labels, ()), rid, polygon, F(1), 3)
        for rid in (-1, 1)
    )
    assert left and right and left.children and right.children
    result = _integrate(polygon, F(1), ((left,), (right,)), 10)
    assert result['local'][0] > 0 and result['remote'][0] > 0
    assert result['overlap'] == (0, 0)


def test_width_is_full_inclusive_and_zero_lower_bound_is_not_a_hit():
    from topomt.dfnd._sweep import _measurement

    positive = _measurement((F(1), F(2)), 2, F(1, 4))
    assert positive['status'] == 'bounded' and _area(positive['area']) == F(3, 8)
    unknown = _measurement((F(0), F(1)), 2, F(1, 4))
    assert unknown['status'] == 'bounded' and unknown['area'] is None
    assert _interval(unknown) == (0, F(1, 4))
    wider = _measurement((F(1), F(2)), 2, F(1, 4) - F(1, 2**70))
    assert wider['status'] == 'unresolved' and wider['area'] is None
