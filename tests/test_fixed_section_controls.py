"""Check the paired solves by direct propagation over individual crossings."""

import gzip
import json
from collections import Counter, defaultdict
from fractions import Fraction as F

from devtools.benchlab import fixed_sections as study

SCALE = 10**21


def _frozen():
    with gzip.open(study.CASE / 'fixed_sections_v1.json.gz') as stream:
        return json.load(stream)['cases']


def _crossings(model, graph, axis, areas):
    """Mark the plane from the supporting triangles, independent of side labels."""
    x = {a.source_id: a.center[axis] for a in model.atoms}
    positions = {p['id']: {x[i] for i in p['atom_indices']} for p in graph['patches']}
    exits = defaultdict(list)
    for kind in ('patches', 'seams'):
        for p in graph[kind]:
            v, *rest = p['region_ids']
            if not rest and not p['on_hull']:
                continue
            coords = set.union(*(positions[i] for i in p.get('patch_ids', [p['id']])))
            mark = (
                'near' if coords == {F(1, 4)} else 'far' if coords == {F(1, 2)} else ''
            )
            pair = tuple(map(F, areas[kind + '_nm2'][str(p['id'])]))
            if rest:
                (u,) = rest
                exits[v].append((u, mark, pair))
                exits[u].append((v, mark, pair))
            else:
                exits[v].append((None, mark, pair))
    return exits


def _transitions(exits, rule):
    table = {}
    for v, row in exits.items():
        # Round every step down. All discarded mass, including uncertainty
        # in areas, remains in the final upper bound for every event.
        maximum = sum(hi for _, _, (_, hi) in row)
        table[v] = [
            (u, mark, SCALE // len(row) if rule == 'count' else SCALE * lo // maximum)
            for u, mark, (lo, _) in row
        ]
    return table


def _propagate(table, targets, start):
    transient = Counter({(start, ''): SCALE})
    absorbed: Counter[str] = Counter()
    for _ in range(2048):
        remaining: Counter[tuple[int, str]] = Counter()
        for (node, side), mass in transient.items():
            for u, plane, weight in table[node]:
                first = side or plane
                amount = mass * weight // SCALE
                if u in targets:
                    assert first
                    absorbed[first + '_' + targets[u]] += amount
                elif amount:
                    remaining[u, first] += amount
        transient = remaining
        if sum(transient.values()) < SCALE // 10**11:
            break
    error = SCALE - sum(absorbed.values())
    assert 0 <= error < SCALE // 10**8
    return absorbed, error


def test_individual_crossings_reproduce_joint_probabilities():
    areas = study._read(study.CASE / 'branch_areas_v1.json.gz', study.AREAS)
    checked = 0
    for name, case in _frozen().items():
        model, graph, walk = study.support.receive(name)
        for axis, arm in enumerate(('east', 'north')):
            targets = {None: 'ocean'}
            for side in ('center', 'outer'):
                targets.update(
                    dict.fromkeys(walk['arms'][arm]['footprints'][side], side)
                )
            exits = _crossings(model, graph, axis, areas['cases'][name])
            for rule in ('count', 'area'):
                table = _transitions(exits, rule)
                for v, values in case['arms'][arm][rule]['nodes'].items():
                    observed, err = _propagate(table, targets, int(v))
                    for plane in ('near', 'far'):
                        for target in ('center', 'outer', 'ocean'):
                            key = plane + '_' + target
                            lo, hi = map(F, values[key])
                            assert observed[key] <= SCALE * hi
                            assert SCALE * lo <= observed[key] + err
                    checked += 1
    assert checked == 170


def _north(name, case, areas):
    model, graph, walk = study.support.receive(name)
    row = case['arms']['north']
    band = set(row['band'])
    # Check one wet region per retained carrier before using its atom IDs.
    keys = {
        i: tuple(c['atom_indices'])
        for c in graph['cells']
        for i in c['region_ids']
        if i in band
    }
    assert len(set(keys.values())) == len(band) == 6
    exits = _crossings(model, graph, 1, areas)
    starts = walk['arms']['north']['starts']
    masses = {keys[int(v)]: s['volume_nm3'] for v, s in starts.items()}
    weights = defaultdict(list)
    for v in band:
        for u, mark, pair in exits[v]:
            assert (u not in band) == bool(mark)
            weights[keys[v], mark or keys[u]].append(pair)
    return (
        weights,
        masses,
        {keys[v]: row['area']['nodes'][str(v)]['near'] for v in band},
    )


def test_north_section_subdivision_preserves_free_area_per_source():
    cases = _frozen()
    areas = study._read(study.CASE / 'branch_areas_v1.json.gz', study.AREAS)['cases']
    base, masses, hits = _north('original', cases['original'], areas['original'])
    for name in ('east_inner', 'east_outer'):
        other, starts, probs = _north(name, cases[name], areas[name])
        assert (
            masses == starts
            and base.keys() == other.keys()
            and hits.keys() == probs.keys()
        )
        assert all(study.branch._matches(p, probs[v]) for v, p in hits.items())
        assert sum(k == 'near' for _, k in base) == 2
        for key, parts in base.items():
            if key[1] == 'near':
                assert (len(parts), len(other[key])) == (2, 1)
            else:
                assert sorted(parts) == sorted(other[key])
            lower, upper = map(sum, zip(*parts, strict=True))
            low, high = map(sum, zip(*other[key], strict=True))
            assert max(lower, low) <= min(upper, high)
