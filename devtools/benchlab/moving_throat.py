"""Compare the same tube with its largest ring in two different positions."""

import argparse
import json
from collections import Counter
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

from devtools.benchlab.branch_attachment import _carriers, _partition_matches
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.graph_boundaries import METHODS, compare
from devtools.benchlab.graph_boundary_study import score
from devtools.benchlab.probe_access_volumes import _check_model, native_data
from devtools.benchlab.two_chamber_tube import CASE, INPUT_DIGEST
from devtools.reference_validator.model import Atom, Box, Model, Tetrahedron, point
from topomt import pyunitwizard as puw
from topomt.dfnd.mouth_profile import _crossing_kernel

INPUT = '3ccd91f753642a172446a55f1bf3a9dd8814a1204d15ee744dec5bfac60e7178'
PROTOCOL = '95177812531ae9369db32dcd4ef947fb8e22e712ba1c17cf34b9ad432fff3f65'


def _spec():
    raw = (CASE / 'moving_throat_v1.json').read_bytes()
    cfg = json.loads(raw)
    if (
        sha256(raw).hexdigest() != INPUT
        or cfg['parent_input_sha256'] != INPUT_DIGEST
        or sha256((CASE / 'moving_throat_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The moving-throat control has changed')
    return cfg


def model_for(name: str) -> Model:
    """Build the exact received atomic balls and their center hull."""
    cfg = _spec()
    large_x = cfg['ring_x'][cfg['large_ring'][name]]
    centers = product(cfg['ring_x'], cfg['corner_offsets'], cfg['corner_offsets'])
    atoms = tuple(
        Atom(
            i,
            point(p),
            Fraction(cfg['large_radius' if p[0] == large_x else 'ordinary_radius']),
        )
        for i, p in enumerate(centers)
    )
    return Model(
        atoms,
        Fraction(cfg['probes'][0]),
        Box(atoms[0].center, atoms[-1].center),
        INPUT,
        interpretation='received_binary64_nm',
    )


def transfer(
    nodes: set[int], mouths: list[set[int]], pieces: list[tuple[set[int], set[int]]]
) -> dict:
    """Transfer unique carrier owners through a one-to-one overlap of mouth supports."""
    if len(mouths) != 2 or len(pieces) != 2:
        raise ValueError('Expected two mouths and two surviving components')
    used: set[int] = set()
    result: dict[str, list[int]] = {'a': [], 'b': []}
    matches = []
    for group, end in pieces:
        if used & group or not group <= nodes or not end <= group:
            raise ValueError('Invalid carrier correspondence')
        used.update(group)
        matches.append([k for k, s in zip(('a', 'b'), mouths, strict=True) if s & end])
    for (group, _), choices in zip(pieces, matches, strict=True):
        if len(choices) == 1 and sum(choices[0] in other for other in matches) == 1:
            result[choices[0]] = sorted(group)
    result['tie'] = sorted(nodes - set(result['a']) - set(result['b']))
    return result


def _verify(model, graph):
    queries = {
        str(n['id']): point(list(map(Fraction, n['witness_nm'])))
        for n in graph['nodes']
    }
    proof, _ = _measure_with_context(model, queries)
    labels = [proof['locations'][str(n['id'])]['region'] for n in graph['nodes']]
    owners = [n['component_id'] for n in graph['nodes']]
    if not all(
        v['free'] for v in proof['locations'].values()
    ) or not _partition_matches(owners, labels, set(proof['incidence'])):
        raise ArithmeticError('Independent regional owners differ')
    mapping = dict(zip(owners, labels, strict=True))
    if proof['openings'] != 2 or any(
        len(c['opening_ids']) != len(proof['incidence'][mapping[c['id']]])
        for c in graph['components']
    ):
        raise ArithmeticError('Independent opening counts differ')
    return proof


def _loss_check(model, large, carrier):
    # An absent descendant could signal a missing correspondence. Check
    # the whole tetrahedron at both registered radii with every atom.
    centers = {a.source_id: a.center for a in model.atoms}
    domain = Tetrahedron(tuple(centers[i] for i in carrier))
    checks = [
        _measure_with_context(replace(m, domain=domain), {})[0] for m in (model, large)
    ]
    if [c['regions'] for c in checks] != [1, 0]:
        raise ArithmeticError('Unverified loss of a wet carrier')
    return checks


def _observe(base):
    model = model_for(base)
    open_data = native_data(model, backend='python')
    large = replace(model, probe=Fraction(_spec()['probes'][1]))
    split = open_data.at_probe(
        puw.quantity(float(large.probe), 'nm'), backend='python', workers=1
    )
    _check_model(split, large)
    if open_data.network is not split.network:
        raise ValueError('Both probes require the same mesh')
    graph = open_data.dfn.region_graph
    restricted = split.dfn.region_graph
    if graph is None or restricted is None:
        raise ValueError('Both probes require strict graphs')
    (component,) = graph['components']
    carriers = _carriers(graph)
    order = sorted(tuple(sorted(ids)) for ids in carriers.values())
    index = {key: i for i, key in enumerate(order)}
    lookup = {v: index[tuple(sorted(ids))] for v, ids in carriers.items()}
    adj, ends = _crossing_kernel(graph, component)
    edges = {
        lookup[v]: Counter({lookup[w]: n for w, n in row.items()})
        for v, row in adj.items()
    }
    mouths = sorted([sorted(lookup[v] for v in support) for support in ends.values()])
    a, b = map(set, mouths)
    estimate = compare(edges, a, b)
    survivors = {
        v: index[tuple(sorted(ids))] for v, ids in _carriers(restricted).items()
    }
    pieces = []
    for c in restricted['components']:
        _, ends = _crossing_kernel(restricted, c)
        (end,) = ends.values()
        pieces.append(
            ({survivors[v] for v in c['region_ids']}, {survivors[v] for v in end})
        )
    estimate['two_probes'] = transfer(set(edges), [a, b], pieces)
    cut = estimate['two_probes']
    lost = sorted(
        [v, u, n] for v in cut['a'] for u, n in edges[v].items() if u in cut['b']
    )

    # Only now use the reference plane to orient and score the predictions.
    x = {atom.source_id: atom.center[0] for atom in model.atoms}
    largest = max(a.radius for a in model.atoms)
    (plane,) = {atom.center[0] for atom in model.atoms if atom.radius == largest}
    halves = {}
    for i, ids in enumerate(order):
        if max(x[k] for k in ids) <= plane:
            halves[i] = -1
        elif min(x[k] for k in ids) >= plane:
            halves[i] = 1
    (first,) = {halves[v] for v in a}
    if {halves[v] for v in b} != {-first}:
        raise ValueError('Mouth supports must occupy opposite halves')
    expected = {i: 'a' if side == first else 'b' for i, side in halves.items()}
    return dict(
        graph=dict(carriers=order, edges=edges, mouths=mouths),
        estimate=estimate,
        survivors=[dict(nodes=sorted(g), end=sorted(s)) for g, s in pieces],
        lost=lost,
        loss_checks={
            v: _loss_check(model, large, order[v])
            for v in edges.keys() - set(survivors.values())
        },
        witness_to_node=[lookup, survivors],
        expected=expected,
        straddling=sorted(edges.keys() - expected.keys()),
        scores={m: score(estimate[m], expected) for m in (*METHODS, 'two_probes')},
        references=[_verify(model, graph), _verify(large, restricted)],
        input_attribution=[open_data.attribution, split.attribution],
        result_keys=[d.dfn.parameters['result_key'] for d in (open_data, split)],
    )


def run() -> dict:
    """Check the analytical pair and compare open graphs before interpreting scores."""
    early, late = _observe('early'), _observe('late')
    same = early['graph'] == late['graph']
    changed = None
    if same:
        changed = sorted(
            i
            for i in early['expected'].keys() & late['expected'].keys()
            if early['expected'][i] != late['expected'][i]
        )
        if any(early['estimate'][k] != late['estimate'][k] for k in METHODS):
            raise ArithmeticError('Identical graph inputs yielded different fields')
    return dict(
        schema='topomt.benchlab.moving-throat/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        early=early,
        late=late,
        same_graph=same,
        changed=changed,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, run())
