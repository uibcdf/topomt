"""Evaluate graph-only boundaries on the staggered chamber and two-chamber tube."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import partial
from hashlib import sha256
from pathlib import Path
from statistics import median
from timeit import repeat

from devtools.benchlab import two_chamber_tube as tube
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.graph_boundaries import (
    METHODS,
    _capacity,
    _current,
    _cut,
    _flood,
    compare,
    keep_together,
)
from devtools.benchlab.multiarm_chamber import CASE, _config
from topomt._ackredit import attributed
from topomt.dfnd.mouth_profile import _crossing_kernel

PROTOCOL = 'c2136391f42a17b817157fe73cb437f124d158e4c9ee69cce5dc5a2124654784'
BRANCHES = 'bb571ef6635dd38787801276915931b171d5c38deacd5e6d5f65af659423a189'
REFERENCE = '1a9e868c4d1bb765d46d0d4148a0c87ae36acc5c8486a07e53c560a640a01e1f'
PROBE = 0.215
RESULTS = 'c67abf21cc5f4ea80539b26e19df7334c970d0828c2baefe85a1c10f8074520f'


def score(partition: dict, expected: dict) -> dict:
    """Count every tested member exactly once, preserving ties and errors."""
    sides = {key: set(partition[key]) for key in ('a', 'b', 'tie')}
    labels = {v: k for k, group in sides.items() for v in group}
    if (
        len(labels) != sum(map(len, sides.values()))
        or not expected.keys() <= labels.keys()
    ):
        raise ValueError('Invalid partition of the test support')
    return dict(
        correct=sorted(v for v, k in expected.items() if labels[v] == k),
        wrong=sorted(v for v, k in expected.items() if labels[v] not in (k, 'tie')),
        undecided=sorted(sides['tie'] & expected.keys()),
    )


def _measure(edges, a, b):
    result = compare(edges, a, b)
    return dict(a=sorted(a), b=sorted(b), **result)


def _counts(rows):
    return {int(v): Counter({int(u): n for u, n in r.items()}) for v, r in rows.items()}


def _chamber():
    row = _read(CASE / 'branch_attachment_v1.json.gz', BRANCHES)['cuts']['original_137']
    edges = _counts(row['edges'])
    arms = {}
    for name in ('east', 'north'):
        source = row['arms'][name]
        targets = source['footprints']
        a, b = set(targets['center']), set(targets['outer'])
        result = _measure(edges, a, b)
        first = targets['first']
        if set(first) != set(map(int, source['starts'])) or any(
            s['hits'][2] != '0' or s['hits'][0] != result['current']['voltage'][int(v)]
            for v, s in source['starts'].items()
        ):
            raise ArithmeticError(
                'The stored branch walk must reproduce these voltages'
            )
        window = Fraction(_config()['window_locations_nm'][name])
        if window not in (Fraction(1, 4), Fraction(1, 2)):
            raise ValueError('Unknown first-span position')
        label = 'a' if window == Fraction(1, 2) else 'b'
        scores = {m: score(result[m], dict.fromkeys(first, label)) for m in METHODS}
        arms[name] = dict(
            **result,
            first=first,
            expected=label,
            scores=scores,
            walk_matched=True,
            exploratory_cost=keep_together(edges, a, b, set(first)),
        )
    return dict(
        input_sha256=BRANCHES,
        input_attribution=row['scientific_attribution'],
        result_key=row['open_result_key'],
        edges=edges,
        arms=arms,
    )


def _half_labels(graph, a, b):
    # A tetrahedron in one closed half has all its full-dimensional support
    # there. A straddling carrier would require a separate spatial assessment.
    x = {i: coord for i, coord, *_ in tube.read_input()['atoms']}
    cells = {c['tetrahedron_id']: c['atom_indices'] for c in graph['cells']}
    halves = {}
    for node in graph['nodes']:
        signs = {x[i] for i in cells[node['tetrahedron_id']]} - {0}
        if len(signs) == 1:
            halves[node['id']] = signs.pop()
    left, right = {halves.get(i) for i in a}, {halves.get(i) for i in b}
    if len(left) != 1 or len(right) != 1 or left == right or None in left | right:
        raise ValueError('A different mouth must lie in each half')
    return {v: 'a' if side in left else 'b' for v, side in halves.items()}


def _tube():
    data = tube.native_data(PROBE, backend='python')
    graph = data.dfn.region_graph
    if graph is None:
        raise ValueError('Expected a strict region graph')
    (component,) = graph['components']
    edges, mouths = _crossing_kernel(graph, component)
    a, b = (set(mouths[m]) for m in sorted(mouths))
    result = _measure(edges, a, b)

    raw = (tube.CASE / 'reference_v1.json').read_bytes()
    reference = tube.reference_profile(PROBE)
    archived = json.loads(raw)
    if (
        sha256(raw).hexdigest() != REFERENCE
        or archived['input_sha256'] != tube.INPUT_DIGEST
        or reference not in archived['profiles']
        or (reference['n_regions'], reference['n_openings']) != (1, 2)
    ):
        raise ArithmeticError(
            'Independent tube topology differs from the frozen reference'
        )
    expected = _half_labels(graph, a, b)
    scores = {m: score(result[m], expected) for m in METHODS}
    missing = sorted(edges.keys() - expected.keys())
    middle = None
    if not missing:
        capacity = _capacity(edges, {v for v, k in expected.items() if k == 'a'})
        minimum = capacity == result['cut']['capacity']
        middle = dict(
            capacity=capacity,
            minimum=minimum,
            unique_minimum=minimum and not result['cut']['tie'],
        )
    return dict(
        input_sha256=tube.INPUT_DIGEST,
        input_attribution=data.attribution,
        result_key=data.dfn.parameters['result_key'],
        edges=edges,
        **result,
        reference_sha256=REFERENCE,
        reference=reference,
        expected=expected,
        straddling=missing,
        middle=middle,
        scores=scores,
    )


def run() -> dict:
    """Measure both cases using the registered inputs and review labels afterwards."""
    if (
        sha256((CASE / 'graph_boundaries_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The graph boundary protocol changed')
    return dict(
        schema='topomt.benchlab.graph-boundaries/1',
        protocol_sha256=PROTOCOL,
        chamber=_chamber(),
        tube=_tube(),
    )


def load_results() -> dict:
    """Read the byte-verified study without executing any solver."""
    return _read(CASE / 'graph_boundaries_v1.json.gz', RESULTS)


@attributed('dfnd', route='benchlab')
def timings(data: dict, repeats: int = 31) -> dict:
    """Time each warm graph calculation independently on a single thread."""
    measurements: dict[str, dict] = {}
    for name, row in [*data['chamber']['arms'].items(), ('tube', data['tube'])]:
        edges = _counts(row.get('edges', data['chamber']['edges']))
        a, b = set(row['a']), set(row['b'])
        measurements[name] = {}
        for key, method in zip(METHODS, (_flood, _cut, _current), strict=True):
            # Warm imports, capture backend credit and check replay before timing.
            if json.loads(json.dumps(method(edges, a, b))) != row[key]:
                raise ArithmeticError('Timed field differs from the stored calculation')
            elapsed = repeat(partial(method, edges, a, b), repeat=repeats, number=1)
            measurements[name][key] = median(elapsed) * 1000
    return dict(repeats=repeats, median_ms=measurements)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument('--output', type=Path)
    action.add_argument('--time', action='store_true')
    args = parser.parse_args()
    if args.time:
        print(json.dumps(timings(load_results())['median_ms'], indent=2))
    else:
        _write(args.output, run())
