"""Verify automatically bracketed throat events on the four- and five-ring tubes."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from time import perf_counter

from devtools.benchlab import adaptive_throat as rule
from devtools.benchlab import moving_throat as prior
from devtools.benchlab.branch_attachment import _carriers
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.graph_boundary_study import score
from devtools.benchlab.probe_access_volumes import _check_model, native_data
from devtools.reference_validator.model import Atom, Box, Model, point
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

PROTOCOL = '3f96a6f30dbe09f0fb8a87a196246cf980f2946310b3b2db38144231b5ee9f50'
INPUT = '86cbba7a3536c14199b9e4065645512cda948e6850b200162e45182c114528ad'
RULE = 'e851411b0d65043cce0ba7ef8e6ceab14fd91bf4269316247e0db70c1ece3e03'


def fixture(name: str) -> Model:
    """Receive the two development models or the independent five-ring transfer."""
    raw = (prior.CASE / 'adaptive_throat_v1.json').read_bytes()
    spec = json.loads(raw)
    if (
        sha256(raw).hexdigest() != INPUT
        or spec['parent_sha256'] != prior.INPUT
        or sha256((prior.CASE / 'adaptive_throat_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
        or spec['width'] != rule.WIDTH
        or spec['max_doublings'] != 4
    ):
        raise ValueError('Unregistered probe selection inputs')
    if name in spec['development']:
        return prior.model_for(name)
    cfg = spec['transfer']
    if name != cfg['name']:
        raise ValueError('Unknown throat control')
    parent = prior._spec()
    large = cfg['ring_x'][cfg['large_ring']]
    centers = product(cfg['ring_x'], parent['corner_offsets'], parent['corner_offsets'])
    atoms = tuple(
        Atom(
            i,
            point(p),
            Fraction(
                cfg['large_radius'] if p[0] == large else parent['ordinary_radius']
            ),
        )
        for i, p in enumerate(centers)
    )
    return Model(
        atoms,
        Fraction(spec['start']),
        Box(atoms[0].center, atoms[-1].center),
        INPUT,
        interpretation='received_binary64_nm',
    )


def _loss_event(base, cache, carrier):
    # Independent predicate. Reuse a graph only if its radius matches.
    start = base.dfn.query.probe_radius

    def survives(radius):
        if radius not in cache:
            cache[radius] = base.at_probe(
                puw.quantity(radius, 'nm'), backend='python', workers=1
            )
        ids = _carriers(cache[radius].dfn.region_graph)
        return {15} if any(tuple(sorted(a)) == carrier for a in ids.values()) else set()

    if not survives(start) or survives(2 * start):
        raise ValueError('Node 15 extinction is unbracketed')
    return rule._bisect({15: [start, 2 * start]}, survives)[15]


def _reference(model, search):
    # These tubes have four equal corners per ring and uniform spacing.
    x = {a.source_id: a.center[0] for a in model.atoms}
    largest = max(a.radius for a in model.atoms)
    (plane,) = {x[a.source_id] for a in model.atoms if a.radius == largest}
    (squared,) = {a.center[1] ** 2 + a.center[2] ** 2 for a in model.atoms}
    lo, hi = map(Fraction, search['bounds'])
    if not (lo + largest) ** 2 < squared <= (hi + largest) ** 2:
        raise ArithmeticError('Search missed the analytic throat')
    sides = {}
    for i, ids in enumerate(search['carriers']):
        if max(x[k] for k in ids) <= plane:
            sides[i] = 'a'
        elif min(x[k] for k in ids) >= plane:
            sides[i] = 'b'
    left, right = search['samples'][0]['groups'][0][1]
    if {sides[v] for v in left} != {'a'} or {sides[v] for v in right} != {'b'}:
        raise ValueError('Check the registered orientation')
    return sides


@attributed('dfnd', route='benchlab')
def measure(name: str) -> dict:
    """Run a frozen search before querying the geometric reference and former probe."""
    model = fixture(name)
    base = native_data(model, backend='python')
    start = perf_counter()
    search, cache = rule.search(base)
    elapsed = perf_counter() - start
    if search['selected'] is None:
        return dict(search=search)
    models = [replace(model, probe=Fraction(r)) for r in search['bounds']]
    proofs = []
    for cut in models:
        data = cache[float(cut.probe)]
        _check_model(data, cut)
        proofs.append(prior._verify(cut, data.dfn.region_graph))
    if [p['regions'] for p in proofs] != [1, 2]:
        raise ArithmeticError('The independent reference did not separate')
    expected = _reference(model, search)
    rows = search['carriers']
    lo, hi = models
    at_lower = {
        tuple(sorted(ids))
        for ids in _carriers(cache[float(lo.probe)].dfn.region_graph).values()
    }
    losses = {
        i: prior._loss_check(lo, hi, rows[i])
        for i in search['sides']['tie']
        if rows[i] in at_lower
    }
    result = dict(
        search=search,
        search_seconds=elapsed,
        proofs=proofs,
        expected=expected,
        loss_checks=losses,
        analytic_bracket=True,
        scores=score(search['sides'], expected),
        straddling=sorted(set(range(len(rows))) - expected.keys()),
    )
    if name == 'late':
        result['loss_15'] = _loss_event(base, cache, rows[15])
    if name == 'long':
        old = base.at_probe(puw.quantity(0.220, 'nm'), backend='python', workers=1)
        graph = old.dfn.region_graph
        if graph is None:
            raise ValueError('Missing comparison graph')
        groups = rule._groups(graph, {ids: i for i, ids in enumerate(rows)})
        ends = search['samples'][0]['groups'][0][1]
        result.update(
            former_probe_status=rule.state(groups, list(map(set, ends))),
            former_probe_key=old.dfn.parameters['result_key'],
        )
    return result


def run() -> dict:
    """Record the fixed search and all independent checks on the registered cases."""
    return dict(
        schema='topomt.benchlab.adaptive-throat/1',
        protocol_sha256=PROTOCOL,
        rule_sha256=sha256(Path(rule.__file__).read_bytes()).hexdigest(),
        input_sha256=INPUT,
        cases={name: measure(name) for name in ('early', 'late', 'long')},
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, run())
