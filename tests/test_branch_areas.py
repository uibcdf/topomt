"""Conductance and cut controls for the chamber experiment."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import branch_areas as study
from devtools.reference_validator.verify._interval import _exact, _Interval
from topomt.dfnd._component_graph import _partition


def test_split_passages_and_ocean_are_counted_once():
    graph = dict(
        nodes=[dict(id=i) for i in range(3)],
        patches=[
            dict(id=0, region_ids=[0, 1], on_hull=False),
            dict(id=1, region_ids=[0, 1], on_hull=False),
            dict(id=2, region_ids=[1], on_hull=False, seam_ids=[0]),
            dict(id=3, region_ids=[2], on_hull=False, seam_ids=[0]),
            dict(id=4, region_ids=[1], on_hull=True),
        ],
        seams=[dict(id=0, region_ids=[1, 2])],
    )
    edges, ocean = study.network(
        graph, {i: _exact(v) for i, v in enumerate((1, 2, 5, 5, 2))}, {0: _exact(5)}
    )
    assert edges[1] == {0: _exact(3), 2: _exact(5)}
    assert ocean == {1: _exact(2)}
    assert study.bounds(edges, ocean, {0}, {2})[1] == tuple(
        _exact(F(i, 10)) for i in (3, 5, 2)
    )


def test_uncertain_weight_and_elimination_on_a_chain():
    w = _Interval(F(2), F(3))
    edges = {
        0: {1: w},
        1: {0: w, 2: _exact(1)},
        2: {1: _exact(1), 3: _exact(1)},
        3: {2: _exact(1)},
    }
    fields = study.bounds(edges, {}, {0}, {3})
    for u in (F(2), F(5, 2), F(3)):
        for node, p in [(1, 2 * u / (1 + 2 * u)), (2, u / (1 + 2 * u))]:
            assert fields[node][0].lower <= p <= fields[node][0].upper
            assert fields[node][2] == _exact(0)
    assert study.cuts(edges, {0}, {3}, {1, 2})['preference'] == 'inward'
    edges[0][1] = edges[1][0] = _Interval(F(1), F(2))
    assert study.cuts(edges, {0}, {3}, {1, 2})['preference'] == 'unresolved'
    edges[4] = {}
    with pytest.raises(ValueError, match='absorbing'):
        study.bounds(edges, {}, {0}, {3})


def test_missing_seam_cannot_be_dropped():
    model, graph, _ = study.support.receive('original')
    graph['seams'].pop()
    with pytest.raises(ValueError, match='seam|witness'):
        study.inventory(model, graph)


def test_five_mesh_replay():
    raw = (study.support.CASE / 'branch_areas_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == 'ba0d8f78b034571a7f02efc0763f3c846adaba4f33d0244720c8ab8dca9152c5'
    )
    saved = json.loads(gzip.decompress(raw))
    current = json.loads(json.dumps(study.run()))
    assert (
        current['cases'].keys()
        == saved['cases'].keys()
        == study.check.results()['cases'].keys()
    )
    for name, case in current['cases'].items():
        archived = saved['cases'][name]
        for result in (case, archived):
            assert result.pop('scientific_attribution')['references']
        assert case == archived
        for arm in case['arms'].values():
            for law in ('uniform', 'volume'):
                assert arm[law]['ocean'] == ['0', '0']
                a, b = map(F, arm[law]['center'])
                assert 0 < a <= b < 1 and b - a < F(1, 10**8)


def test_physical_sections_reproduce_both_constrained_costs():
    """Post hoc check against independent square tilings and explicit edge removal."""
    with gzip.open(study.support.CASE / 'branch_areas_v1.json.gz') as f:
        saved = json.load(f)
    for name, case in saved['cases'].items():
        model, graph, walk = study.support.receive(name)
        atoms = {a.source_id: a.center for a in model.atoms}
        for axis, arm in enumerate(('east', 'north')):
            targets = walk['arms'][arm]
            a, first, b = (
                set(targets['footprints'][k]) for k in ('center', 'first', 'outer')
            )
            for j, (station, side) in enumerate(((F(1, 4), 'b'), (F(1, 2), 'a'))):
                plane = {
                    p['id']
                    for p in graph['patches']
                    if all(atoms[i][axis] == station for i in p['atom_indices'])
                }
                edges = study._counts(walk['edges'])
                total = _exact(0)
                for kind in ('patches', 'seams'):
                    for record in graph[kind]:
                        if (
                            len(record['region_ids']) != 2
                            or not set(record.get('patch_ids', [record['id']])) <= plane
                        ):
                            continue
                        u, v = record['region_ids']
                        for x, y in ((u, v), (v, u)):
                            assert edges[x][y] > 0
                            edges[x][y] -= 1
                            if not edges[x][y]:
                                del edges[x][y]
                        total += _Interval(
                            *map(F, case[kind + '_nm2'][str(record['id'])])
                        )
                left, right = map(set, _partition(edges, edges))
                if a <= right:
                    left, right = right, left
                assert (
                    a <= left
                    and b <= right
                    and first <= (left if side == 'a' else right)
                )
                assert (
                    study.support._record(total) == case['arms'][arm]['cuts_nm2'][side]
                )
                low, high = map(F, targets['area_nm2'][j])
                assert low <= total.lower <= total.upper <= high
