"""Check one dry target with no, one or multiple incident shores."""

from fractions import Fraction as F
from itertools import permutations

import pytest

from devtools.benchlab import passage_banks as passage
from devtools.benchlab.shore_reach import _shore_inputs
from devtools.reference_validator.verify._interval import _exact, _pi
from tests.test_feature_shore_reach import _capture, _parents
from tests.test_swept_component import _asymmetric, _ring, _split
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends


def _bounds(record):
    return tuple(F(puw.get_value(q, to_unit='nm**3')) for q in record['interval'])


def _cell(topo, atoms):
    (tid,) = [
        tid
        for tid, cell in topo.dfnd.get_face_contacts()['cells'].items()
        if cell['atom_indices'] == list(atoms)
    ]
    return tid


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_dry_cell_without_a_shore(backend):
    _, data = _ring()
    topo = _capture(data, backend)
    (fid,) = _parents(topo)
    tid = _cell(topo, (0, 1, 4, 5))
    before = topo.to_records()
    assert tid not in topo.get_feature_face_contacts(fid)['cells']
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        row = topo.get_feature_dry_sweep(
            fid,
            tetrahedron_id=tid,
            depth=10,
            source_depth=1,
            max_width=puw.quantity(0.0, 'angstroms**3'),
        )
    assert row['feature_id'] == fid and row['tetrahedron_id'] == tid
    assert row['atom_indices'] == [0, 1, 4, 5] and row['shores'] == {}
    assert row['source_attribution'] == topo.dfnd.attribution
    assert set(row['sources']) == set(row['region_ids'])
    assert _bounds(row['total']) == (F(5, 16), F(5, 16))
    lo, hi = _bounds(row['union'])
    assert F(5, 432) <= lo < hi < F(5, 16)
    assert row['union']['status'] == 'unresolved' and row['union']['volume'] is None
    assert topo.to_records() == before
    copy = topo.copy()
    copy.rename_feature(fid, 'sealed')
    other = copy.get_feature_dry_sweep(
        'sealed',
        tetrahedron_id=tid,
        depth=10,
        source_depth=1,
        max_width=puw.quantity(1000.0, 'angstroms**3'),
    )
    assert _bounds(other['union']) == (lo, hi)
    assert other['union']['status'] == 'bounded'
    assert lo <= puw.get_value(other['union']['volume'], to_unit='nm**3') <= hi
    assert puw.get_value(other['max_width'], to_unit='nm**3') == pytest.approx(1.0)


def test_two_shores_one_cell_and_a_third_source_across_the_edge():
    _, data = _asymmetric()
    topo = _capture(data)
    (fid,) = _parents(topo)
    faces = topo.get_feature_face_contacts(fid)
    tid = _cell(topo, (0, 2, 3, 4))
    row = topo.get_feature_dry_sweep(fid, tetrahedron_id=tid, depth=10)
    assert set(row['shores']) == {
        pid for pid, p in faces['pieces'].items() if p['kind'] == 'shore'
    }
    by_atoms = {
        tuple(faces['cells'][s['wet_tetrahedron_id']]['atom_indices']): s
        for s in row['shores'].values()
    }
    a, b = by_atoms[0, 1, 2, 4], by_atoms[0, 2, 3, 5]
    assert a['wet_tetrahedron_id'] != b['wet_tetrahedron_id']
    assert set(a['local_region_ids']).isdisjoint(b['local_region_ids'])
    # The upper neighbor misses. A center in (0,1,2,5) can reach the
    # target even though only atoms 0 and 2 are common to both cells.
    (other,) = set(row['region_ids']) - set(
        a['local_region_ids'] + b['local_region_ids']
    )
    assert row['sources'][other]['atom_indices'] == [0, 1, 2, 5]
    assert _bounds(a['local']) == _bounds(a['overlap']) == (0, 0)
    assert _bounds(a['remote']) == _bounds(row['union'])
    assert _bounds(b['overlap'])[0] > 0
    assert _bounds(b['local'])[0] + _bounds(b['remote'])[0] > _bounds(row['union'])[1]
    lo, hi = _bounds(row['union'])
    assert 0 < lo <= hi <= F(2, 3)
    assert 'union' not in a and 'union' not in b
    assert 'area' not in row['union'] and row['union']['volume'] is None


def test_split_carriers_and_credit(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    _, data = _split()
    topo = _capture(data)
    first, second = _parents(topo)
    tid = next(
        i
        for i, c in topo.dfnd.get_face_contacts()['cells'].items()
        if c['state'] == 'dry'
    )
    with ackredit.session('dry-sweep'):
        rows = [
            topo.get_feature_dry_sweep(
                fid,
                tetrahedron_id=tid,
                depth=9,
                source_depth=1,
                max_width=puw.quantity(0.0, 'nm**3'),
            )
            for fid in (first, second, first)
        ]
    assert _bounds(rows[0]['union']) == _bounds(rows[2]['union'])
    assert set(rows[0]['sources']).isdisjoint(rows[1]['sources'])
    assert rows[0]['component_key'] != rows[1]['component_key']
    for row in rows:
        assert _bounds(row['union'])[0] > 0
        assert row['union']['status'] == 'unresolved'
        assert {
            r['context']['method'] for r in row['scientific_attribution']['references']
        } == {'component_analysis'}
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    same = topo.get_feature_dry_sweep(
        first, tetrahedron_id=tid, depth=9, source_depth=1
    )
    assert same['scientific_attribution']['status'] == 'unavailable'
    assert _bounds(same['union']) == _bounds(rows[0]['union'])


def test_invalid_requests_and_corrupted_support():
    _, data = _ring()
    topo = _capture(data)
    (fid,) = _parents(topo)
    tid = _cell(topo, (0, 1, 4, 5))
    for request in (
        {'tetrahedron_id': None},
        {'tetrahedron_id': True},
        {'tetrahedron_id': -1},
        {'source_depth': 7},
        {'depth': True},
        {'depth': 19},
        {'max_width': -1},
        {'max_width': puw.quantity(-1.0, 'nm**3')},
        {'max_width': puw.quantity(1.0, 'nm**2')},
        {'max_width': puw.quantity([1.0], 'nm**3')},
        {'max_width': puw.quantity(float('inf'), 'nm**3')},
    ):
        with pytest.raises(ArgumentError):
            topo.get_feature_dry_sweep(fid, **{'tetrahedron_id': tid, **request})
    for invalid in (999, _cell(topo, (0, 1, 2, 3))):
        with pytest.raises(ValueError):
            topo.get_feature_dry_sweep(fid, tetrahedron_id=invalid)
    for field, value in (
        ('node_indices', [tid, tid]),
        ('tetrahedron_support', []),
        ('component_key', 'stale'),
    ):
        bad = topo.copy()
        setattr(bad.dfnd.dfn.components.dry[0], field, value)
        with pytest.raises(ValueError):
            bad.get_feature_dry_sweep(fid, tetrahedron_id=tid)
    topo.dfnd.dfn.region_graph['cells'][tid]['atom_indices'] = [0, 1, 2, 3]
    with pytest.raises(ValueError):
        topo.get_feature_dry_sweep(fid, tetrahedron_id=tid)


def test_near_tangency_keeps_possible_coverage_and_rejects_flat_target():
    from tests.test_feature_shore_areas import _ball
    from topomt.dfnd.core.dry_sweep import _integrate_cell

    vertices = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
    for shift in (F(0), F(1, 2**42)):
        source = (_ball(shift - 1, 0, 0),)
        lo, hi = _integrate_cell(vertices, F(1), (source,), 0)['union']
        # An exact tangency and a tiny positive cap can round to the
        # same grid points. Neither admits a positive lower bound here.
        assert lo == 0 < hi
    with pytest.raises(ValueError, match='full-dimensional'):
        _integrate_cell((*vertices[:3], (1, 1, 0)), F(1), ((),), 0)


def test_affine_cut_fractions():
    from topomt.dfnd.core.dry_sweep import _fraction

    for values, expected in [
        ((0, 0, 0, 0), 0),
        ((-1, 0, 0, 0), 1),
        ((-1, 1, 1, 1), F(1, 8)),
        ((1, -1, -1, -1), F(7, 8)),
        ((-1, -1, 1, 1), F(1, 2)),
        ((-1, -2, 0, 1), F(5, 6)),
    ]:
        for order in set(permutations(values)):
            assert _fraction(order) == expected


@pytest.mark.parametrize('moving', [False, True])
def test_known_lens_and_capsule(moving):
    from tests.test_swept_union import _TET
    from topomt.dfnd.core.body_sweep import _Cloud
    from topomt.dfnd.core.dry_sweep import _integrate_cell
    from topomt.dfnd.core.shore_reach import _projectable

    groups = []
    for sign in (-1, 1):
        positions = [F(sign * i, 4) for i in range(5)] if moving else [F(sign, 2)]
        cloud = _projectable([(x, 0, 0) for x in positions])
        groups.append((_Cloud(cloud, (cloud[0], cloud[-1])),))
    result = _integrate_cell(_TET, F(1), groups, 12)
    pi = _pi(24)
    for bounds, ratio in [
        (result['union'], F(10, 3) if moving else F(9, 4)),
        (result['by_group'][0]['overlap'], F(4, 3) if moving else F(5, 12)),
    ]:
        exact = pi * _exact(ratio)
        lo, hi = bounds
        assert 0 < lo <= exact.lower <= exact.upper <= hi < result['total'][0]


def test_duplicated_sources_and_insufficient_corners():
    from tests.test_feature_shore_areas import _ball
    from tests.test_swept_union import _TET
    from topomt.dfnd.core.dry_sweep import _integrate_cell

    corners = tuple(_ball(*p) for p in _TET)
    row = _integrate_cell(_TET, F(1), (corners, corners, ()), 0)
    assert row['union'][0] < row['total'][0]
    assert row['by_group'][0] == row['by_group'][1]
    whole = (_ball(0, 0, 0),)
    full = _integrate_cell(_TET, F(10), (whole, whole, whole), 0)
    assert full['union'] == full['total'] == full['by_group'][0]['overlap']
    assert _integrate_cell(_TET, F(1), ((),), 0)['union'] == (0, 0)


@pytest.mark.parametrize(
    'case,radius,sid,atoms,negative,depth,union,overlap',
    [
        (
            passage.GROOVE,
            2.2,
            3,
            (109, 111, 113, 127),
            (212, 214, 238, 239),
            15,
            (7.032, 8.539),
            (5.570, 6.774),
        ),
        (
            passage.GROOVE,
            2.2,
            3,
            (109, 111, 113, 127),
            (212, 214, 238, 239),
            17,
            (7.266, 8.296),
            (5.803, 6.564),
        ),
        (
            passage.TUBE,
            1.4,
            1,
            (0, 1, 6, 8),
            (7, 34, 35, 79),
            15,
            (0.04372, 0.05482),
            (0.04372, 0.05447),
        ),
    ],
)
def test_frozen_cell(case, radius, sid, atoms, negative, depth, union, overlap):
    model, data, _, _ = passage._receive(case, radius, 'python')
    topo = _capture(data)
    (fid,) = _parents(topo)
    ref, _, _, _, poly = next(
        r for r in _shore_inputs(model, topo.dfnd) if r[0]['dry_interface_id'] == sid
    )
    tid = _cell(topo, atoms)
    assert tid == ref['tetrahedron_id']
    wet = ref['neighbor_tetrahedron_id']
    result = topo.get_feature_dry_sweep(fid, tetrahedron_id=tid, depth=depth)
    assert result['atom_indices'] == list(atoms)
    (pid,) = [
        pid
        for pid, s in result['shores'].items()
        if s['wet_tetrahedron_id'] == wet
        and {tuple(map(F, p)) for p in s['polygon_nm']} == set(poly)
    ]
    shore = result['shores'][pid]
    assert (
        shore['polygon_nm']
        == topo.get_feature_face_contacts(fid)['pieces'][pid]['polygon_nm']
    )
    for measured, (low, high) in [
        (result['union'], union),
        (shore['overlap'], overlap),
    ]:
        a, b = _bounds(measured)
        assert low <= 1000 * a <= 1000 * b <= high
    if depth == 15:
        far = topo.get_feature_dry_sweep(
            fid, tetrahedron_id=_cell(topo, negative), depth=0
        )
        assert far['union']['status'] == 'exact'
        assert _bounds(far['union']) == (0, 0)


@pytest.mark.parametrize(
    'case,radius,atoms,reference',
    [
        (passage.GROOVE, 2.2, (109, 111, 113, 127), (7.592473, 7.784804)),
        (passage.TUBE, 1.4, (0, 1, 6, 8), (0.048564, 0.049346)),
    ],
)
def test_refined_cell(case, radius, atoms, reference):
    _, data, _, _ = passage._receive(case, radius, 'python')
    topo = _capture(data)
    (fid,) = _parents(topo)
    tid = _cell(topo, atoms)
    result = topo.get_feature_dry_sweep(
        fid,
        tetrahedron_id=tid,
        depth=12,
        source_depth=2,
        max_width=puw.quantity(0.5, 'angstroms**3'),
    )
    assert result['union']['status'] == 'bounded'
    lo, hi = _bounds(result['union'])
    assert 0 < lo <= puw.get_value(result['union']['volume'], to_unit='nm**3') <= hi
    assert 1000 * lo <= reference[1] and 1000 * hi >= reference[0]
    assert hi - lo <= min(F(1, 2000), _bounds(result['total'])[0] / 20, lo / 10)
