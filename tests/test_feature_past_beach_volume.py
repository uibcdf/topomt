"""Bound a finite parent's sweep over the complete dry support."""

from fractions import Fraction as F

import pytest

from tests.test_feature_dry_sweep import _bounds
from tests.test_feature_shore_reach import _capture, _parents
from tests.test_swept_component import _asymmetric, _query, _ring, _split
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends


def _contains(measured, reference):
    lo, hi = _bounds(measured)
    return lo <= reference[1] and hi >= reference[0]


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_edge_target_counts_even_in_a_sealed_parent(backend):
    _, data = _ring()
    topo = _capture(data, backend)
    (fid,) = _parents(topo)
    before = topo.to_records()
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        row = topo.get_feature_past_beach_volume(
            fid, depth=13, source_depth=1, max_width=puw.quantity(100.0, 'angstroms**3')
        )
    assert (
        row['feature_id'] == fid and row['source_attribution'] == topo.dfnd.attribution
    )
    assert set(row['sources']) == set(row['region_ids'])
    assert _bounds(row['total']) == (F(15, 16), F(15, 16))
    assert row['union']['status'] == 'bounded'
    lo, hi = _bounds(row['union'])
    assert 0 < lo < hi and hi - lo <= F(1, 10)
    assert lo <= puw.get_value(row['union']['volume'], to_unit='nm**3') <= hi
    assert _contains(row['union'], (0.339202, 0.420170))
    assert len(row['cells']) == 3 and not row['undecided']
    (edge,) = [cell for cell in row['cells'].values() if not cell['shore_ids']]
    assert edge['atom_indices'] == [0, 1, 4, 5]
    assert _bounds(edge['union']) == _bounds(row['without_shore'])
    assert _bounds(edge['union'])[0] >= F(5, 432)
    assert lo > _bounds(row['with_shore'])[0]
    assert set(row['cells']) == {
        i
        for i, c in topo.dfnd.get_face_contacts()['cells'].items()
        if c['state'] == 'dry'
    }
    for tid, cell in row['cells'].items():
        assert cell['reach'] == 'reached'
        other = topo.get_feature_dry_sweep(
            fid, tetrahedron_id=tid, depth=cell['depth'], source_depth=1
        )
        assert set(cell['shore_ids']) == set(other['shores'])
        assert _contains(cell['union'], _bounds(other['union']))
    assert topo.to_records() == before


def test_two_shores_one_target():
    _, data = _asymmetric()
    topo = _capture(data)
    (fid,) = _parents(topo)
    row = topo.get_feature_past_beach_volume(
        fid, max_width=puw.quantity(0.1, 'nm**3'), source_depth=1
    )
    (target,) = row['cells'].values()
    assert len(target['shore_ids']) == 2
    assert (
        _bounds(target['union']) == _bounds(row['union']) == _bounds(row['with_shore'])
    )
    assert _bounds(row['without_shore']) == (0, 0)
    assert _contains(row['union'], (0.208882, 0.275452))
    assert row['union']['status'] == 'bounded'


def test_empty_support_is_exact():
    _, data = _query(
        [(0, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 0)], [F(1, 8)] * 4, F(1, 8), (1, 1)
    )
    topo = _capture(data)
    (fid,) = _parents(topo)
    row = topo.get_feature_past_beach_volume(fid, max_steps=0)
    assert row['cells'] == {} and row['refinements'] == [] and row['undecided'] == []
    for key in ('total', 'union', 'with_shore', 'without_shore'):
        assert row[key]['status'] == 'exact' and _bounds(row[key]) == (0, 0)


def test_independent_owners_and_credit(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    _, data = _split()
    topo = _capture(data)
    a, b = _parents(topo)
    with ackredit.session('past-beach'):
        rows = [
            topo.get_feature_past_beach_volume(
                fid, max_width=puw.quantity(0.1, 'nm**3'), source_depth=1
            )
            for fid in (a, b, a)
        ]
    assert rows[0]['component_key'] != rows[1]['component_key']
    assert set(rows[0]['sources']).isdisjoint(rows[1]['sources'])
    assert rows[0]['cells'].keys() == rows[1]['cells'].keys()
    for row in rows:
        assert _contains(row['union'], (0.069534, 0.129296))
        assert row['union']['status'] == 'bounded' and _bounds(row['union'])[0] > 0
        assert {
            r['context']['method'] for r in row['scientific_attribution']['references']
        } == {'component_analysis'}
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    copy = topo.copy()
    copy.rename_feature(a, 'first')
    other = copy.get_feature_past_beach_volume(
        'first', max_width=puw.quantity(0.1, 'nm**3'), source_depth=1
    )
    assert other['scientific_attribution']['status'] == 'unavailable'
    assert _bounds(other['union']) == _bounds(rows[0]['union'])


def test_bounded_work_and_invalid_inputs():
    _, data = _ring()
    topo = _capture(data)
    (fid,) = _parents(topo)
    for invalid in (
        {'depth': False},
        {'source_depth': 7},
        {'max_steps': -1},
        {'max_steps': True},
        {'max_width': 1.0},
        {'max_width': puw.quantity(1.0, 'nm**2')},
    ):
        with pytest.raises(ArgumentError):
            topo.get_feature_past_beach_volume(fid, **invalid)
    first = topo.get_feature_past_beach_volume(fid, max_steps=0)
    assert not first['refinements']
    assert first['union']['volume'] is None and first['union']['status'] == 'unresolved'
    assert all(c['depth'] == 3 for c in first['cells'].values())
    one = topo.get_feature_past_beach_volume(
        fid, max_steps=1, depth=5, max_width=puw.quantity(0.0, 'nm**3')
    )
    assert len(one['refinements']) == one['width_steps'] == 1
    ((tid, level),) = one['refinements']
    assert level == one['cells'][tid]['depth'] == 5
    assert (
        _bounds(first['union'])[0]
        <= _bounds(one['union'])[0]
        <= _bounds(one['union'])[1]
        <= _bounds(first['union'])[1]
    )
    topo.dfnd.dfn.components.dry[0].node_indices.pop()
    with pytest.raises(ValueError, match='dry'):
        topo.get_feature_past_beach_volume(fid)


def test_sign_budget_is_separate_and_refinement_keeps_both_bounds():
    from topomt.dfnd.past_beach import _refine

    def measure(i, depth):
        if i == 1:
            return F(1), F(5, 4)
        return (F(), F(1, 8)) if depth == 3 else (F(1, 16), F(1, 4))

    def limit(bounds):
        return F(1)

    initial = _refine([1, 2], measure, limit, depth=12, max_steps=0)
    assert initial['undecided'] == [2] and initial['width_steps'] == 0
    result = _refine([2, 1], measure, limit, depth=12, max_steps=1)
    assert result['refinements'] == [(2, 6)] and result['width_steps'] == 0
    assert result['undecided'] == [] and result['bounds'][2] == (F(1, 16), F(1, 8))
    assert result['union'] == (F(17, 16), F(11, 8))

    def incompatible(i, d):
        return (F(0), F(1)) if d == 3 else (F(2), F(3))

    with pytest.raises(ArithmeticError):
        _refine([1], incompatible, limit, depth=6, max_steps=1)


def test_cover_rejects_duplicate_sheets_even_with_distinct_atom_ids():
    from topomt.dfnd.core.mesh_seams import _check_single_cover
    from topomt.dfnd.core.probe_regions import ProbeAtlas

    points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)] * 2
    atlas = ProbeAtlas(points, [0.1] * 8, 0.2)
    _check_single_cover(atlas, [(0, 1, 2, 3)])
    with pytest.raises(ValueError, match='overlap'):
        _check_single_cover(atlas, [(0, 1, 2, 3), (4, 5, 6, 7)])


def test_cover_with_crossed_diagonals_and_flat_rows():
    from types import SimpleNamespace

    from tests.test_dfnd_contact_controls import _triangulations
    from topomt.dfnd.core.mesh_seams import _check_single_cover
    from topomt.dfnd.core.probe_regions import ProbeAtlas
    from topomt.dfnd.face_contacts import _solid_cells

    networks: list[SimpleNamespace] = []
    for graph, solid, crossed in _triangulations(
        'python', [1] * 6, F(1, 2), networks=networks
    ):
        network = networks[-1]
        atlas = ProbeAtlas(network.atom_coords, network.atom_radii, 0.5)
        cells, (_, seams) = _solid_cells(network, atlas, graph)
        assert len(cells) == len(solid) == 4
        assert len(seams) == (4 if crossed else 0)
        _check_single_cover(atlas, solid)
        _check_single_cover(atlas, reversed(solid))


def test_default_budget_checks_dry_and_probe_caps(monkeypatch):
    from topomt.dfnd import past_beach

    def occupied(vertices, radius, groups, depth):
        size = F(vertices)
        return dict(total=(size, size), union=(size, size))

    monkeypatch.setattr(past_beach, '_integrate_cell', occupied)
    for size in (1, 1000):
        survey = past_beach._survey({0: size}, {0: []}, F(1), 1, 3, 0, None)
        target = survey['target']
        if size == 1:
            assert F(99, 10000) < target <= F(1, 100)
        else:
            assert F(4188, 1000) < target < F(4189, 1000)


@pytest.mark.parametrize(
    'case,expected',
    [
        ('surface_groove', (704, 44, 23, 16)),
        ('straight_tube_narrow_dense', (402, 56, 15, 17)),
    ],
)
def test_frozen_passage(case, expected):
    """Replay the public reader and check every cell against saved bounds."""
    from pathlib import Path
    from time import perf_counter, process_time

    from devtools.benchlab.asymmetric_chamber import _read
    from devtools.benchlab.passage_sweep import _ARCHIVES, _budget, _inputs

    saved = _read(
        Path(__file__).resolve().parents[1]
        / 'devguide/evidence/dfnd_passage_sweep_v1.json.gz',
        'cec267848f37decfdc344ea9d4bdd4896a0febe2be2dccf244ba053ef0a2b3a0',
    )[case]
    model, data, _, dry = _inputs(case)
    assert saved['model_sha256'] == model.digest
    assert saved['coverage_sha256'] == _ARCHIVES[case][1]
    assert F(saved['dry_nm3']) == dry
    topo = _capture(data)
    (fid,) = _parents(topo)
    start, cpu = perf_counter(), process_time()
    row = topo.get_feature_past_beach_volume(fid)
    print(
        case,
        'elapsed',
        perf_counter() - start,
        'cpu',
        process_time() - cpu,
        'refinements',
        row['width_steps'],
        len(row['refinements']),
        flush=True,
    )
    assert F(row['probe_radius_nm']) == F(saved['probe_nm'])
    assert row['component_id'] == saved['component_id']
    assert _contains(row['total'], (dry, dry))
    cells = row['cells']
    assert len(cells) == len(saved['rows']) == expected[0]
    for name in ('union', 'with_shore', 'without_shore'):
        print(name, [float(x * 1000) for x in _bounds(row[name])], flush=True)
    assert not row['undecided']
    assert row['union']['status'] == 'bounded'
    low, high = _bounds(row['union'])
    assert high - low <= _budget(dry, model.probe, low)
    assert high - low <= F(puw.get_value(row['target_width'], to_unit='nm**3'))
    assert (
        len(cells),
        sum(c['reach'] == 'reached' for c in cells.values()),
        sum(c['reach'] == 'reached' and not c['shore_ids'] for c in cells.values()),
        sum(c['reach'] == 'excluded' and bool(c['shore_ids']) for c in cells.values()),
    ) == expected
    parts: dict[str, list[tuple[F, F]]] = {'with_shore': [], 'without_shore': []}
    for i, atoms, d, _, _, _, a, b in saved['rows']:
        cell = cells[i]
        assert cell['atom_indices'] == atoms and bool(cell['shore_ids']) == (d == 0)
        reference = (F(a), F(b))
        assert cell['reach'] == ('reached' if F(a) > 0 else 'excluded')
        assert _contains(cell['union'], reference), (i, atoms)
        parts['with_shore' if d == 0 else 'without_shore'].append(reference)
    parts['union'] = parts['with_shore'] + parts['without_shore']
    for name, pairs in parts.items():
        assert _contains(row[name], tuple(map(sum, zip(*pairs))))
