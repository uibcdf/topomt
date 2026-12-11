"""Check the frozen second pass on the original tubes and two new controls."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from math import sqrt
from pathlib import Path

from devtools.benchlab import adaptive_throat as first
from devtools.benchlab import closure_refinement as second
from devtools.benchlab import mouth_competition as prior
from devtools.benchlab.adaptive_throat_study import _reference
from devtools.benchlab.branch_attachment import _carriers
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.graph_boundary_study import score
from devtools.benchlab.moving_throat import transfer
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.two_chamber_tube import CASE
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd.mouth_profile import _crossing_kernel

PROTOCOL = 'bcefa87e00c0058adc3e46697456490e03a24b7c995c030fd532c90260a7d3c8'
ARCHIVE = 'adc160ffcda9657c5933dd8af603bb917ea1dee8352fcccef2502bea3f709b8f'
RULE = 'b248906ce894184c2432f78c7d82100fb87372b60c0fd8c4ff67d9a4889a5e1a'
EXTRA = {'reverse': Fraction(1, 2**25), 'substep': -Fraction(1, 2**34)}


def _model(name):
    if name not in EXTRA:
        return prior.fixture(name)
    base = prior.fixture('simultaneous')
    atoms = tuple(
        replace(a, radius=a.radius + EXTRA[name]) if a.source_id < 4 else a
        for a in base.atoms
    )
    return replace(base, atoms=atoms, source_sha256=PROTOCOL)


def _cut(graph, index, ends, groups):
    pieces = [(set(ids), set(mouths[0])) for ids, mouths in groups]
    sides = transfer(set(index.values()), ends, pieces)
    (component,) = graph['components']
    edges, _ = _crossing_kernel(graph, component)
    numbers = {i: index[tuple(sorted(ids))] for i, ids in _carriers(graph).items()}
    crossings, losses = [], []
    for v, neighbors in edges.items():
        for u, count in neighbors.items():
            i, j = numbers[v], numbers[u]
            if i in sides['a'] and j in sides['b']:
                crossings.append([i, j, count])
            if i < j and (i in sides['tie'] or j in sides['tie']):
                losses.append([i, j, count])
    return dict(
        sides=sides, crossings=sorted(crossings), incident_on_losses=sorted(losses)
    )


def _predict(base):
    initial, cache = first.search(base)
    groups = {s['probe_nm']: s['groups'] for s in initial['samples']}
    ends = list(map(set, initial['samples'][0]['groups'][0][1]))
    index = {ids: i for i, ids in enumerate(initial['carriers'])}

    def observe(r):
        data = base.at_probe(puw.quantity(r, 'nm'), backend='python', workers=1)
        if data.network is not base.network or data.dfn.query.probe_radius != r:
            raise ValueError('Refinement changed the mesh or query')
        cache[r] = data
        groups[r] = first._groups(data.dfn.region_graph, index)
        return groups[r]

    lo, hi = initial['bounds']
    refined = second.refine(ends, (lo, hi), groups[lo], groups[hi], observe)
    for sample in refined['samples']:
        sample['result_key'] = cache[sample['probe_nm']].dfn.parameters['result_key']
    result = dict(initial=initial, refined=refined)
    chosen = refined['selected'] or initial['selected']
    if chosen is not None:
        result['cut'] = _cut(base.dfn.region_graph, index, ends, groups[chosen])
    return result, cache


@attributed('dfnd', route='benchlab')
def measure(name: str) -> dict:
    """Select probes from observations before evaluating the independent reference."""
    model = _model(name)
    base = native_data(model, backend='python')
    result, cache = _predict(base)
    lo, hi = result['refined']['bounds']
    left, throat = model.atoms[0].radius, model.atoms[4].radius
    largest = max(left, throat)
    if (
        not (Fraction(lo) + largest) ** 2
        < Fraction(9, 32)
        <= (Fraction(hi) + largest) ** 2
    ):
        raise ArithmeticError('First threshold outside the final interval')
    probes = dict(lower=lo, upper=hi)
    if left != throat:
        # Round only the proposed independent query. Certify its location exactly.
        middle = sqrt(9 / 32) - float((left + throat) / 2)
        if (
            not (Fraction(middle) + min(left, throat)) ** 2
            < Fraction(9, 32)
            <= (Fraction(middle) + largest) ** 2
        ):
            raise ArithmeticError('Control is outside the gap')
        probes['inside'] = middle
        cache[middle] = base.at_probe(
            puw.quantity(middle, 'nm'), backend='python', workers=1
        )
    result['checks'] = {
        key: prior._check(cache[r], replace(model, probe=Fraction(r)))
        for key, r in probes.items()
    }
    if 'cut' in result:
        search = dict(result['initial'], bounds=[lo, hi])
        expected = _reference(model, search)
        if len(expected) != len(search['carriers']):
            raise ArithmeticError('Missing reference side')
        result['scores'] = score(result['cut']['sides'], expected)
    return result


def run() -> dict:
    """Verify the original 20-query histories and retain the second-pass evidence."""
    raw = (CASE / 'mouth_competition_results_v1.json.gz').read_bytes()
    if (
        sha256(raw).hexdigest() != ARCHIVE
        or sha256((CASE / 'closure_refinement_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
        or sha256(Path(second.__file__).read_bytes()).hexdigest() != RULE
    ):
        raise ValueError('Changed protocol, initial observations or second pass')
    previous = json.loads(gzip.decompress(raw))['cases']
    cases = {name: measure(name) for name in (*previous, *EXTRA)}
    for name, old in previous.items():
        if json.loads(json.dumps(cases[name]['initial'])) != old['search']:
            raise ArithmeticError('Original graph history changed')
    return dict(
        schema='topomt.benchlab.closure-refinement/1',
        original_sha256=ARCHIVE,
        protocol_sha256=PROTOCOL,
        rule_sha256=RULE,
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, run())
