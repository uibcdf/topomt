"""Freeze alternative spatial votes on the strict DFN before reference scoring."""

import argparse
import gzip
import json
from fractions import Fraction
from hashlib import sha256
from heapq import heapify, heappop, heappush
from math import isqrt
from pathlib import Path
from typing import Literal

from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.component_scoped_lineage import CASE, CONTROLS, observe
from devtools.benchlab.offset_window import INPUT as OFFSET_INPUT
from devtools.benchlab.offset_window import _move_ring, config, model
from devtools.benchlab.probe_access_volumes import native_data
from devtools.reference_validator.model import Model, point
from topomt.dfnd._component_graph import _incidence

INPUT = '9f9bce900f9795212449dfa9cd01f40ea08ef7d3964a409151df38da646cb483'
PROTOCOL = '71cfbd2a2594083e0c241bd460b12d61fe7f37242767b2ef714de75e95642268'


def _length_bounds(squared: Fraction, bits: int) -> tuple[int, int]:
    scaled = squared.numerator << (2 * bits)
    lower = isqrt(scaled // squared.denominator)
    upper = lower + (lower * lower * squared.denominator != scaled)
    return lower, upper


def _squared(a, b) -> Fraction:
    return sum(((x - y) ** 2 for x, y in zip(a, b, strict=True)), Fraction(0))


def _distances(adjacency, weights, seeds, endpoint: int) -> dict[int, int]:
    distances = dict.fromkeys(seeds, 0)
    pending = [(0, i) for i in seeds]
    heapify(pending)
    while pending:
        distance, i = heappop(pending)
        if distance != distances[i]:
            continue
        for j in adjacency[i]:
            candidate = distance + weights[min(i, j), max(i, j)][endpoint]
            if j not in distances or candidate < distances[j]:
                distances[j] = candidate
                heappush(pending, (candidate, j))
    return distances


def _geometric_votes(adjacency, witnesses, central, arm, ties, bits: int) -> dict:
    weights = {
        (i, j): _length_bounds(_squared(witnesses[i], witnesses[j]), bits)
        for i, neighbors in adjacency.items()
        for j in neighbors
        if i < j
    }
    seeds_by_side = {'central': central, 'arm': arm}
    bounds = {
        name: [_distances(adjacency, weights, seeds, endpoint) for endpoint in (0, 1)]
        for name, seeds in seeds_by_side.items()
    }
    votes = {}
    for i in ties:
        lengths = {name: [lo[i], hi[i]] for name, (lo, hi) in bounds.items()}
        direct = {
            name: min(_squared(witnesses[i], witnesses[j]) for j in seeds)
            for name, seeds in seeds_by_side.items()
        }
        weighted_vote = 'unresolved'
        if lengths['central'][1] < lengths['arm'][0]:
            weighted_vote = 'central'
        elif lengths['arm'][1] < lengths['central'][0]:
            weighted_vote = 'arm'
        direct_vote = 'unresolved'
        if direct['central'] != direct['arm']:
            direct_vote = min(direct, key=direct.__getitem__)
        votes[i] = dict(
            graph_lengths=lengths,
            direct_squared_nm2={name: str(v) for name, v in direct.items()},
            weighted_vote=weighted_vote,
            direct_vote=direct_vote,
        )
    return votes


def registration() -> dict:
    """Read the frozen criteria and fixture identities."""
    cfg = _read('geometric_votes_input_v1.json', INPUT)
    if (
        sha256((CASE / 'geometric_votes_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
        or cfg['offset_input_sha256'] != OFFSET_INPUT
    ):
        raise ValueError('The geometric protocol or offset parent has changed')
    return cfg


def held_out(radius: float) -> Model:
    """Build the registered south-offset control at one probe radius."""
    return _move_ring(
        model('straight', radius),
        config(),
        registration()['held_out_translation_lattice'],
        INPUT,
    )


def _observe(
    source: Model,
    radii: list,
    calibration: dict,
    bits: int,
    *,
    backend: Literal['python', 'rust'],
) -> dict:
    out = observe(source, radii, calibration, backend=backend)
    if out['status'] != 'selected':
        return out
    data = native_data(source, backend=backend)
    graph = data.dfn.region_graph
    assert graph is not None
    if data.dfn.parameters['result_key'] != out['cuts'][0]['result_key']:
        raise ValueError('Geometric votes must use the predicted open graph')
    component = next(
        c for c in graph['components'] if c['id'] == out['open_component_id']
    )
    adjacency, _, _ = _incidence(graph, component)
    witnesses = {
        n['id']: point(list(map(Fraction, n['witness_nm'])))
        for n in graph['nodes']
        if n['id'] in adjacency
    }
    selection = out['lineage']['selection']
    supports = out['supports']
    votes = _geometric_votes(
        adjacency,
        witnesses,
        supports['footprint'],
        selection['competing'],
        selection['ties'],
        bits,
    )
    initial = set(supports['nearer'])
    fallback = set(supports['relative_or_tied'])
    for method in ('weighted', 'direct'):
        supports[method] = sorted(
            initial.union(
                i
                for i, v in votes.items()
                if v[method + '_vote'] == 'central'
                or (v[method + '_vote'] == 'unresolved' and i in fallback)
            )
        )
    out['geometric_votes'] = votes
    return out


def _both(source: Model, radii: list, calibration: dict, bits: int) -> dict:
    python = _observe(source, radii, calibration, bits, backend='python')
    rust = _observe(source, radii, calibration, bits, backend='rust')
    receipts = dict(
        python=python.pop('scientific_attribution', None),
        rust=rust.pop('scientific_attribution', None),
    )
    if python != rust:
        raise ValueError('Geometric votes differ between the Python and Rust routes')
    return dict(python, scientific_attribution=receipts)


def predict() -> dict:
    """Replay frozen controls and freeze the transfer prediction."""
    cfg = registration()
    stable = _read(
        'component_lineage_predictions_v1.json.gz', cfg['lineage_predictions_sha256']
    )
    calibration = _read(
        'neck_predictions_v1.json.gz', cfg['calibration_predictions_sha256']
    )['calibration']
    states = {}
    for state, fixture, filename, digest in CONTROLS:
        old = _read(filename, digest)['states'][state]
        radii = [cut['probe_nm'] for cut in old['cuts']]
        states[state] = _both(
            fixture(state, radii[0]), radii, calibration, cfg['length_interval_bits']
        )
        _check_replay(state, states[state], old)
    radii = config()['probe_radii_nm']
    for state, source in (
        ('offset', model('offset', radii[0])),
        ('held_out', held_out(radii[0])),
    ):
        states[state] = _both(source, radii, calibration, cfg['length_interval_bits'])
    _check_replay('offset', states['offset'], stable['offset'])
    return dict(
        schema='topomt.benchlab.geometric-votes.predictions/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        length_unit_nm=f'1/{2 ** cfg["length_interval_bits"]}',
        states=states,
    )


def _check_replay(state: str, current: dict, old: dict) -> None:
    saved = json.loads(json.dumps(current))
    if any(saved[k] != old[k] for k in ('status', 'cuts', 'lineage', 'votes')) or (
        saved['supports']['relative_or_tied'] != old['supports']['relative_or_tied']
    ):
        raise ValueError(f'Frozen graph or baseline selection differs for {state}')


def _write(output: Path, value: dict) -> None:
    output.write_bytes(
        gzip.compress(
            json.dumps(value, sort_keys=True, separators=(',', ':')).encode(),
            mtime=0,
        )
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, predict())
