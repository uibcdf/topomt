"""Separate connectivity of probe centers from overlap of their swept bodies."""

from fractions import Fraction as F

import pytest

from tests.test_feature_dry_sweep import _bounds
from tests.test_feature_face_contacts import _result
from tests.test_feature_shore_reach import _capture, _parents
from tests.test_swept_component import _ring, _split
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends


def _gates(topo, radius):
    """Recheck an independent construction using the received floats in Å."""
    network = topo.dfnd.network
    xyz = [tuple(10 * F(v) for v in row) for row in network.atom_coords]
    a, b, c = xyz[4][0], xyz[1][1], xyz[4][2]
    assert xyz == [
        (0, -b, 0),
        (0, b, 0),
        (-a, 0, c),
        (-a, 0, -c),
        (a, 0, c),
        (a, 0, -c),
    ]
    (r,) = {10 * F(v) for v in network.atom_radii}
    p = 10 * F(topo.dfnd.dfn.query.probe_radius)
    assert (a, b, c, r, p) == pytest.approx((8, 2, 2, 1.7, radius))
    limit = (p + r) ** 2
    # At y=0, B contains the open triangle |x|/a < z/c < 1.
    x, z = (
        (F(135, 100) if radius == 1.4 else F(4)),
        F(198 if radius != 1.6 else 150, 100),
    )
    assert 0 < x / a < z / c < 1
    assert min((x - i) ** 2 + j**2 + (z - k) ** 2 for i, j, k in xyz) > limit
    # Symmetry gives the opposite pose. Along their connecting segment
    # the four distant atoms are always at least a-x away.
    assert (a - x) ** 2 > limit
    if radius == 1:
        assert b**2 + z**2 > limit
    else:
        # Everywhere in the hull the nearer central atom is at squared
        # distance <= X²+b²+c², so free centers cannot cross X=0.
        gap2 = limit - b**2 - c**2
        assert gap2 > 0
        if radius == 1.4:
            assert x < p  # the midpoint is interior to both balls and B
        else:
            assert gap2 > p**2  # even the bodies stay on opposite sides
    return 4 * (2 * a) * (2 * b) * c / 6


def test_analytic_gates():
    r = F(17, 10)
    threshold = (8 - r**2) / (2 * r)
    assert threshold == F(511, 340)
    assert (r + threshold) ** 2 - 8 == threshold**2
    for radius in (1.0, 1.4, 1.6):
        assert float(_gates(_result(radius), radius)) == pytest.approx(256 / 3)


def _compatible(first, second):
    assert max(first[0], second[0]) <= min(first[1], second[1])


def _check_summary(row):
    low, high = _bounds(row['union'])
    assert 0 <= _bounds(row['center'])[0] <= low <= high <= _bounds(row['total'])[1]
    shared = _bounds(row['overlap'])
    assert 0 <= shared[0] <= shared[1] <= high
    parts = [shared]
    for owner in row['by_feature'].values():
        single = _bounds(owner['swept'])
        assert _bounds(owner['center'])[0] <= single[0] <= single[1] <= high
        assert _bounds(owner['overlap']) == shared  # one or two parents here
        exclusive = _bounds(owner['exclusive'])
        _compatible(single, tuple(map(sum, zip(shared, exclusive))))
        parts.append(exclusive)
    _compatible((low, high), tuple(map(sum, zip(*parts))))


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('radius', [1.0, 1.4, 1.6])
def test_gates_sweeps(backend, radius):
    topo = _result(radius, backend=backend)
    expected = _gates(topo, radius) / 1000
    before = topo.to_records()
    ids = _parents(topo)
    assert len(ids) == (1 if radius == 1 else 2)
    row = topo.get_swept_volume(ids, depth=9 if radius == 1.4 else 6)
    assert row['result_key'] == topo.dfnd.dfn.parameters['result_key']
    assert row['mesh_key'] == topo.dfnd.get_face_contacts()['mesh_key']
    assert set(row['owners']) == set(row['by_feature']) == set(ids)
    for fid, owner in row['owners'].items():
        assert owner['component_key'] == topo[fid].component_key
        assert set(owner['sources']) == set(topo[fid].region_ids)
        assert _bounds(row['by_feature'][fid]['center']) == _bounds(
            topo.get_feature_center_volume(fid)
        )
        assert _bounds(row['by_feature'][fid]['exclusive'])[0] > 0
    _compatible(_bounds(row['total']), (expected, expected))
    assert _bounds(row['dry']['total']) == (0, 0)
    assert _bounds(row['union']) == _bounds(row['wet']['union'])
    assert row['union']['volume'] is None
    assert len(row['cells']) == 4
    for summary in (row, row['wet'], row['dry'], *row['cells'].values()):
        _check_summary(summary)
    for cell in row['cells'].values():
        assert cell['state'] == 'wet'
        shared = _bounds(cell['overlap'])
        if radius == 1.4 and cell['atom_indices'] in ([0, 1, 2, 4], [0, 1, 3, 5]):
            assert len(cell['region_ids']) == 2
            assert shared[0] > 0
        else:
            assert shared == (0, 0)
    assert (_bounds(row['overlap'])[0] > 0) == (radius == 1.4)
    assert topo.to_records() == before


def test_single_owner_covers_every_target_and_retains_past_beach():
    _, data = _ring()
    topo = _capture(data)
    (fid,) = _parents(topo)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        row = topo.get_swept_volume(
            fid, depth=7, source_depth=1, max_width=puw.quantity(0.0, 'angstroms**3')
        )
    assert row['union']['volume'] is None and row['union']['status'] == 'unresolved'
    assert _bounds(row['union']) == _bounds(row['by_feature'][fid]['exclusive'])
    assert _bounds(row['overlap']) == (0, 0)
    assert len(row['cells']) == 4
    past = topo.get_feature_past_beach_volume(
        fid, depth=7, source_depth=1, max_width=puw.quantity(0.0, 'nm**3')
    )
    assert _bounds(row['dry']['union']) == _bounds(past['union'])
    for tid, dry in past['cells'].items():
        cell = row['cells'][tid]
        assert cell['state'] == 'dry' and not cell['region_ids']
        assert _bounds(cell['union']) == _bounds(dry['union'])
        if not dry['shore_ids']:
            assert _bounds(cell['union'])[0] >= F(5, 432)
    _check_summary(row)


def test_selection_order_identity_and_credit(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    _, data = _split()
    topo = _capture(data)
    a, b = _parents(topo)
    with ackredit.session('swept-volume'):
        row = topo.get_swept_volume(
            {b, a}, depth=6, max_width=puw.quantity(10000.0, 'angstroms**3')
        )
    assert row['source_attribution'] == topo.dfnd.attribution
    assert {
        r['context']['method'] for r in row['scientific_attribution']['references']
    } == {'component_analysis'}
    assert row['union']['status'] == 'bounded' and row['union']['volume'] is not None
    assert _bounds(row['dry']['union'])[0] > 0
    assert set(row['owners'][a]['sources']).isdisjoint(row['owners'][b]['sources'])
    _check_summary(row)
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    topo.rename_feature(a, 'new')
    again = topo.get_swept_volume(('new', b), depth=6)
    assert again['scientific_attribution']['status'] == 'unavailable'
    assert _bounds(again['union']) == _bounds(row['union'])
    single = topo.get_swept_volume('new', depth=6)
    _compatible(_bounds(single['union']), _bounds(row['by_feature'][a]['swept']))
    assert _bounds(single['overlap']) == (0, 0)


def test_selection_and_budget_errors():
    topo = _result(1.4)
    a, b = _parents(topo)
    for ids in (None, [], [a, a], [a, 1], {a: b}, ''):
        with pytest.raises(ArgumentError):
            topo.get_swept_volume(ids, depth=0)
    for kw in (
        {'depth': False},
        {'source_depth': 7},
        {'max_width': puw.quantity(1.0, 'nm**2')},
        {'max_width': 1.0},
    ):
        with pytest.raises(ArgumentError):
            topo.get_swept_volume(a, **kw)
    mouth = next(fid for fid in topo if topo[fid].feature_type == 'mouth')
    for invalid in (mouth, 'unknown'):
        with pytest.raises(ValueError):
            topo.get_swept_volume([a, invalid], depth=0)
    topo[a].region_ids = list(topo[b].region_ids)
    with pytest.raises(ValueError):
        topo.get_swept_volume(a, depth=0)


def test_known_lens_and_triple_overlap():
    from devtools.reference_validator.verify._interval import _exact, _pi
    from tests.test_feature_shore_areas import _ball
    from tests.test_swept_union import _TET
    from topomt.dfnd.core.dry_sweep import _integrate_cell

    groups = [(_ball(x, 0, 0),) for x in (F(-1, 2), F(1, 2))]
    lens = _integrate_cell(_TET, F(1), groups, 12, by_owner=True)
    part = lens['by_group'][0]
    assert part['overlap'] == lens['overlap']
    for bounds, factor in [
        (lens['union'], F(9, 4)),
        (lens['overlap'], F(5, 12)),
        (part['swept'], F(4, 3)),
        (part['exclusive'], F(11, 12)),
    ]:
        exact = _pi(24) * _exact(factor)
        assert 0 < bounds[0] <= exact.lower <= exact.upper <= bounds[1]
    full = _integrate_cell(_TET, F(10), groups + [groups[0]], 0, by_owner=True)
    assert full['total'] == full['union'] == full['overlap']
    for owner in full['by_group']:
        assert owner['exclusive'] == (0, 0)
        assert owner['overlap'] == full['overlap']


def _fixed_mesh(mesh):
    """Supply the three prescribed tilings independently of Qhull tie order."""
    from types import SimpleNamespace

    import numpy as np

    neighbors = np.full((len(mesh), 4), -1)
    faces: dict[frozenset[int], tuple[int, int]] = {}
    for i, row in enumerate(mesh):
        for k, vertex in enumerate(row):
            face = frozenset(row) - {vertex}
            if face in faces:
                j, other = faces.pop(face)
                neighbors[i, k], neighbors[j, other] = j, i
            else:
                faces[face] = (i, k)
    return SimpleNamespace(simplices=mesh, neighbors=neighbors)


def _three_tilings(backend, monkeypatch):
    from tests.test_component_shore_reach import _query
    from tests.test_dfnd_contact_controls import _PYRAMIDS, _triangulations
    from topomt import delaunay_mesh

    radii = [F(1, 4)] * 3 + [F(3, 4), F(3, 2), F(3, 2)]
    probe = F(5, 8)
    variants = _triangulations(backend, radii, probe, both_diagonals=True)
    for (_, solid, crossed), dry in zip(variants, [2, 1, 0], strict=True):
        fixed = _fixed_mesh(solid + ([(0, 1, 2, 3)] if crossed else []))
        with monkeypatch.context() as patch:
            patch.setattr(delaunay_mesh, 'Delaunay', lambda points: fixed)
            _, data = _query(_PYRAMIDS, radii, probe, (2, 2))
        yield _capture(data, backend), dry


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_same_sweep_across_three_tilings(backend, monkeypatch):
    rows = []
    for topo, dry in _three_tilings(backend, monkeypatch):
        row = topo.get_swept_volume(_parents(topo), depth=7, source_depth=1)
        assert len(row['cells']) == 4 and len(row['owners']) == 2
        assert sum(c['state'] == 'dry' for c in row['cells'].values()) == dry
        _compatible(_bounds(row['total']), (F(16, 3), F(16, 3)))
        _compatible(_bounds(row['dry']['total']), (F(4 * dry, 3), F(4 * dry, 3)))
        assert (_bounds(row['dry']['union'])[0] > 0) == bool(dry)
        _check_summary(row)
        rows.append(row)
    assert len({r['mesh_key'] for r in rows}) == 3
    for key in ('center', 'union', 'overlap'):
        bounds = [_bounds(r[key]) for r in rows]
        assert max(lo for lo, _ in bounds) <= min(hi for _, hi in bounds)


def test_one_closed_void_and_a_coarse_indeterminate_overlap():
    void = _result(1.4, name='regular_tetrahedron')
    (fid,) = _parents(void)
    assert void[fid].feature_type == 'void'
    row = void.get_swept_volume(fid, depth=0)
    assert 0 < _bounds(row['center'])[0] <= _bounds(row['union'])[0]
    assert _bounds(row['overlap']) == (0, 0)
    topo = _result(1.4)
    result = topo.get_swept_volume(
        _parents(topo), depth=6, max_width=puw.quantity(1.0, 'angstroms**3')
    )
    lo, hi = _bounds(result['overlap'])
    assert lo == 0 < hi and result['overlap']['status'] == 'bounded'
    assert result['overlap']['volume'] is None
    assert result['union']['status'] == 'unresolved'


def test_single_selection_includes_other_parents_carriers():
    topo = _result(1.4)
    a, b = _parents(topo)
    row = topo.get_swept_volume(a, depth=6)
    assert set(row['owners']) == {a}
    assert len(row['cells']) == 4
    other = set(topo[b].region_ids)
    (cell,) = [c for c in row['cells'].values() if set(c['region_ids']) <= other]
    assert cell['state'] == 'wet' and _bounds(cell['center']) == (0, 0)
    assert _bounds(cell['union']) == (0, 0)
    assert _bounds(row['union']) == _bounds(row['by_feature'][a]['exclusive'])
