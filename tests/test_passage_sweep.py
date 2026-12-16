"""Audit complete dry supports before ranking their volume uncertainty."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

import pytest

from devtools.benchlab import passage_sweep
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.dry_banks import _cover
from devtools.benchlab.passage_sweep import _budget, _prepare, _survey
from devtools.benchlab.sweep_precision import _cut_volume
from devtools.benchlab.swept_component import _dry_support
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify._interval import _exact, _Interval
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
    volume,
)
from tests.test_swept_component import _asymmetric, _query, _ring, _split
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor


def test_recheck_archived_coverage_by_source_atoms():
    model, data = _ring()
    dry = _dry_support(model, data)
    cells = data.raw['region_graph']['cells']
    proofs = _cover(model, list(dry.values()))
    coverage = {
        tuple(sorted(cells[i]['atom_indices'])): proof
        for i, proof in zip(dry, proofs, strict=True)
    }
    assert _dry_support(model, data, coverage=dict(reversed(coverage.items()))) == dry
    key = next(iter(coverage))
    with pytest.raises(ValueError, match='coverage'):
        _dry_support(model, data, coverage={**coverage, key: [999]})
    with pytest.raises(ValueError, match='coverage'):
        _dry_support(model, data, coverage={**coverage, (0, 1, 2, 3): []})
    coverage.pop(key)
    with pytest.raises(ValueError, match='coverage'):
        _dry_support(model, data, coverage=coverage)


def test_all_cells_count_once_including_the_cell_without_a_shore():
    model, data = _ring()
    prepared = _prepare(model, data, 1)
    assert len(prepared.shore_cells) == 2
    (other,) = prepared.targets.keys() - prepared.shore_cells
    row = _survey(prepared, depths=(6,), max_steps=0)
    manual = {
        i: _cut_volume(cell.vertices, model.probe, sources, 6)['cut']
        for i, (cell, sources) in prepared.targets.items()
    }
    assert row['by_cell'] == manual
    assert row['bounds'] == sum(manual.values(), _exact(0))
    assert row['by_cell'][other].lower > 0
    assert row['dry_nm3'] == sum(volume(c) for c, _ in prepared.targets.values())
    assert row['status'] == 'unresolved'
    record = passage_sweep._record(
        passage_sweep.GROOVE, model, data, prepared, row['dry_nm3'], row
    )
    assert {v[0] for v in record['rows'] if v[2] == 1} == {other}
    with pytest.raises(ValueError, match='volumes'):
        passage_sweep._record(passage_sweep.GROOVE, model, data, prepared, F(), row)
    data.dfn.components.dry[0].wet_depth_by_tetrahedron[other] = 0
    with pytest.raises(ValueError, match='shore'):
        passage_sweep._record(
            passage_sweep.GROOVE, model, data, prepared, row['dry_nm3'], row
        )


def test_keep_the_two_parents_separate_and_the_multiply_incident_cell_single():
    model, data = _split()
    parents = data.raw['region_graph']['components']
    a, b = [_prepare(model, data, p['id']) for p in parents]
    assert a.component_id != b.component_id
    assert a.targets.keys() == b.targets.keys()
    assert all(_survey(p, depths=(6,))['bounds'].lower > 0 for p in (a, b))
    with pytest.raises(ValueError, match='component'):
        _prepare(model, data, 55)
    both = _prepare(*_asymmetric(), 1)
    assert len(both.shore_cells) == len(both.targets) == 1


def test_empty_support_has_exact_zero_and_no_refinement():
    model, data = _query(
        [(0, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 0)], [F(1, 8)] * 4, F(1, 8), (1, 1)
    )
    row = _survey(_prepare(model, data, 1))
    assert row['bounds'] == _exact(0) and row['status'] == 'met'
    assert not row['by_cell'] and not row['steps']


@pytest.mark.parametrize(
    'case,depth,placements',
    [
        (
            passage_sweep.GROOVE,
            3,
            [
                ((37, 56, 57, 77), '-0.9578 0.025 0.375', '-1.0165 0.1416 0.1997'),
            ],
        ),
        (
            passage_sweep.TUBE,
            2,
            [
                (
                    (51, 53, 59, 61),
                    '-0.03511 -0.03967 0.36592',
                    '-0.04962 -0.17797 0.3778',
                ),
                (
                    (0, 6, 9, 17),
                    '-0.005745 -0.040527 -0.87194',
                    '0.067185 -0.158804 -0.883542',
                ),
            ],
        ),
    ],
)
def test_exact_interior_placements_at_greatest_reached_depth(case, depth, placements):
    # Independent of volume subdivision and of the source enclosure search.
    model, data, proofs, _ = passage_sweep._inputs(case)
    xyz = {a.source_id: a.center for a in model.atoms}
    (bank,) = data.dfn.components.dry
    cells = data.raw['region_graph']['cells']
    by_atoms = {
        tuple(sorted(cells[i]['atom_indices'])): d
        for i, d in bank.wet_depth_by_tetrahedron.items()
    }
    (parent,) = data.dfn.region_graph['components']
    for atoms, center, inside in placements:
        assert atoms in proofs and by_atoms[atoms] == depth
        x, y = (point(list(map(F, coords.split()))) for coords in (center, inside))
        assert point_is_free(model, x) and not point_is_free(model, y)
        target = Tetrahedron(tuple(xyz[a] for a in atoms))
        assert contains(target, y)
        assert all(
            volume(Tetrahedron((*face, y))) > 0
            for face in combinations(target.vertices, 3)
        )
        assert _squared(x, y) < model.probe**2
        location = locate_anchor(data, puw.quantity(list(x), 'nm'), backend='python')
        assert tuple(map(F, location['anchor_nm'])) == x
        assert location['component_id'] == parent['id']


def test_small_unsettled_contribution_survives_success_of_total(monkeypatch):
    prepared = _prepare(*_ring(), 1)
    small, *others = prepared.targets
    vertices = prepared.targets[small][0].vertices

    def measured(cell, probe, sources, depth):
        if cell != vertices:
            return {'cut': _exact(F(1, 10))}
        return {'cut': _Interval(F(depth == 6, 1000), F(1, 500))}

    monkeypatch.setattr(passage_sweep, '_cut_volume', measured)
    limited = _survey(prepared, max_steps=0)
    assert limited['status'] == 'met' and limited['undecided'] == [small]
    settled = _survey(prepared, max_steps=1)
    assert settled['width_steps'] == 0 and settled['steps'] == [(small, 6)]
    assert settled['undecided'] == []
    assert settled['bounds'] == _Interval(F(201, 1000), F(202, 1000))
    assert all(settled['by_cell'][i] == limited['by_cell'][i] for i in others)


def test_total_budget_and_priority_are_independent_of_cell_order():
    assert _budget(F(20), F(1), F(1)) == F(1, 10)
    assert _budget(F(20), F(1), F(3)) == F(1, 5)
    assert F(418, 100) < _budget(F(800), F(1), F(60)) < F(419, 100)
    assert _budget(F(10), F(1), F()) == 0
    prepared = _prepare(*_ring(), 1)
    start = _survey(prepared, depths=(3,))
    before = start['by_cell']
    first = min(before, key=lambda i: (before[i].lower - before[i].upper, i))
    one = _survey(prepared, depths=(3, 6), max_steps=1)
    assert one['steps'] == [(first, 6)]
    assert one['status'] == 'unresolved'
    cell, sources = prepared.targets[first]
    extra = _cut_volume(cell.vertices, prepared.probe, sources, 6)['cut']
    old = before[first]
    combined = _Interval(max(old.lower, extra.lower), min(old.upper, extra.upper))
    assert one['by_cell'] == {**before, first: combined}
    assert one['bounds'] == sum(one['by_cell'].values(), _exact(0))
    complete = _survey(prepared, depths=(3, 6, 9, 12, 13))
    assert complete['status'] == 'met'
    assert complete['steps'][-1][1] == 13
    assert complete['width'] <= complete['max_width']
    assert start['bounds'].lower <= complete['bounds'].lower
    assert complete['bounds'].upper <= start['bounds'].upper
    for schedule in ((), (2, 1), (1, 1), (0, 21), (True,)):
        with pytest.raises(ValueError, match='depth'):
            _survey(prepared, depths=schedule)
    with pytest.raises(ValueError, match='steps'):
        _survey(prepared, max_steps=-1)


@pytest.mark.parametrize(
    'case,expected,missed',
    [
        (passage_sweep.GROOVE, [21, 18, 4, 1], (2677, 3101)),
        (passage_sweep.TUBE, [41, 13, 2], (1268, 1526)),
    ],
)
def test_complete_passage_against_frozen_mesh_and_area_links(case, expected, missed):
    path = (
        Path(__file__).resolve().parents[1]
        / 'devguide/evidence/dfnd_passage_sweep_v1.json.gz'
    )
    study = _read(
        path, 'cec267848f37decfdc344ea9d4bdd4896a0febe2be2dccf244ba053ef0a2b3a0'
    )[case]
    radius, digest = passage_sweep._ARCHIVES[case]
    assert study['coverage_sha256'] == digest
    name = f'passage_{case}_{round(10 * radius)}_v1.json.gz'
    saved = _read(passage_sweep.FOLDER / name, digest)
    assert study['model_sha256'] == saved['source']['model']
    assert study['probe_nm'] == saved['source']['probe_nm']
    graph = saved['graph']
    assert study['dry_nm3'] == graph['dry_nm3']
    rows = study['rows']
    assert len(set(row[0] for row in rows)) == len(rows)
    assert sorted(row[1] for row in rows) == graph['tets']

    # Independent shortest paths on the older face links and crossed diagonals.
    by_atoms = {tuple(row[1]): row[2] for row in rows}
    layers = [by_atoms[tuple(t)] for t in graph['tets']]
    adjacent: dict[int, set[int]] = defaultdict(set)
    for i, j in graph['face_links'] + [s['nodes'] for s in graph['seams']]:
        adjacent[i].add(j)
        adjacent[j].add(i)
    seen = {i: 0 for i, d in enumerate(layers) if d == 0}
    queue = deque(seen)
    while queue:
        i = queue.popleft()
        for j in adjacent[i] - seen.keys():
            seen[j] = seen[i] + 1
            queue.append(j)
    assert [seen[i] for i in range(len(rows))] == layers

    counts: Counter[int] = Counter()
    inside, beyond = _exact(0), _exact(0)
    for _, _, depth, n, lower, upper, lo, hi in rows:
        a = _Interval(F(lo), F(hi))
        assert 0 <= F(lower) <= a.lower <= a.upper <= F(upper)
        if a.upper:
            assert n and a.lower > 0
            counts[depth] += 1
        if depth == 0:
            inside += a
        else:
            beyond += a
    assert counts == Counter(dict(enumerate(expected)))
    total = inside + beyond
    assert study['status'] == 'met'
    assert total.upper - total.lower <= _budget(
        F(study['dry_nm3']), F(study['probe_nm']), total.lower
    )
    assert missed[0] <= 10000 * beyond.lower / (inside.upper + beyond.lower)
    assert 10000 * beyond.upper / (inside.lower + beyond.upper) <= missed[1]
