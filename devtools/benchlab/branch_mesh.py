"""Test whole-branch costs on five meshes representing one strict free space."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import branch_attachment as branch
from devtools.benchlab import graph_boundaries as cuts
from devtools.benchlab import graph_boundary_study as prior
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.multiarm_chamber import CASE
from devtools.benchlab.probe_access_volumes import _check_model, native_data
from devtools.reference_validator.model import Atom, Model, point
from devtools.reference_validator.verify.geometry import _squared, contains
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._component_graph import _partition

INPUT = '9fa44190b9ade03546e95614615628456cd4200c33a8b04a146c198160bd2255'
PROTOCOL = '5631ba1087d5c2afd066734c0135f5828671d68d7342f57e59e95a0807b72c11'


def spec() -> dict:
    """Require the original choices of host, position, sizes and scoring rule."""
    raw = (CASE / 'branch_mesh_v1.json').read_bytes()
    if (
        sha256(raw).hexdigest() != INPUT
        or sha256((CASE / 'branch_mesh_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Branch mesh input or protocol changed')
    return json.loads(raw)


def check_site(base: Model, site: Atom, host: int) -> None:
    """Prove hull preservation and strict exclusion-set containment for every probe."""
    (parent,) = [a for a in base.atoms if a.source_id == host]
    if not (
        contains(base.domain, site.center)
        and 0 < site.radius < parent.radius
        and _squared(parent.center, site.center) < (parent.radius - site.radius) ** 2
    ):
        raise ValueError('Site must be in the hull and strictly contained by its host')


def models(name: str) -> tuple[Model, Model]:
    """Return the open and selection queries on one fixed mesh, in nm."""
    cfg = spec()
    base, selected = branch._model('original', 137)
    if (
        base.digest != cfg['parent_open_model_sha256']
        or selected.digest != cfg['parent_selection_model_sha256']
        or base.probe != Fraction(cfg['open_probe'])
        or selected.probe != Fraction(cfg['selection_probe'])
    ):
        raise ValueError('Unmatched original branch model')
    if name == 'original':
        return base, selected
    host, *xyz = cfg['single_insertions'][name]
    extra = Atom(
        cfg['new_id'], point(list(map(Fraction, xyz))), Fraction(cfg['new_radius'])
    )
    check_site(base, extra, host)
    base = replace(base, atoms=(*base.atoms, extra), source_sha256=INPUT)
    return base, replace(base, probe=selected.probe)


def preference(a: int, b: int) -> str:
    """Keep ties undecided when comparing inward and outward cut costs."""
    if a == b:
        return 'unresolved'
    return 'inward' if a < b else 'outward'


def _group_minimum(edges, left, right, group):
    # Either constant assignment of the group gives a realizable upper bound.
    best = min(
        sum(n for i in group for j, n in edges[i].items() if j in side)
        for side in (left, right)
    )
    if not best:
        return 0
    if len(group) > 24:
        raise ValueError('Too many free nodes to verify this cut by enumeration')
    labels = {i: i in left for i in left | right}

    # Assign from the fixed ends inwards. Each crossing becomes irrevocable
    # once its second endpoint is assigned, even on an incomplete partition.
    def visit(remaining, cost):
        nonlocal best
        if not remaining:
            best = cost
            return
        i = max(
            remaining, key=lambda v: sum(n for j, n in edges[v].items() if j in labels)
        )
        for side in (True, False):
            value = cost + sum(
                n for j, n in edges[i].items() if j in labels and labels[j] != side
            )
            if value < best:
                labels[i] = side
                visit(remaining - {i}, value)
                del labels[i]

    visit(set(group), 0)
    return best


def enumerate_costs(edges: dict, a: set[int], b: set[int], span: set[int]) -> dict:
    """Independently check free and constrained cuts on small chamber corridors.

    Remove the fixed sets and enumerate each remaining component separately.
    A component touching only one side can stay there at zero cost. Restrict
    enumeration to groups of at most 24 nodes. Count undirected crossings
    once, preserving parallel multiplicities.
    """

    def minimum(left, right):
        total = sum(n for i in left for j, n in edges[i].items() if j in right)
        for group in _partition(edges, edges.keys() - left - right):
            total += _group_minimum(edges, left, right, group)
        return total

    return dict(free=minimum(a, b), a=minimum(a | span, b), b=minimum(a, b | span))


def _analyze(edges, arm):
    if arm['status'] != 'measured':
        return dict(status=arm['status'], preference='unresolved')
    a, span, b = (set(arm['footprints'][k]) for k in ('center', 'first', 'outer'))
    free = cuts.compare(edges, a, b)
    together = cuts.keep_together(edges, a, b, span)
    expected = enumerate_costs(edges, a, b, span)
    if (free['cut']['capacity'], together['a'], together['b']) != (
        expected['free'],
        expected['a'],
        expected['b'],
    ):
        raise ArithmeticError('Cut costs disagree with direct enumeration')
    if any(
        s['hits'][2] != '0' or s['hits'][0] != free['current']['voltage'][i]
        for i, s in arm['starts'].items()
    ):
        raise ArithmeticError('Walk can escape or differs from the closed potential')
    inside = sum(n for i in span for j, n in edges[i].items() if j in span and i < j)
    other = sum(n for i in span for j, n in edges[i].items() if j not in a | b | span)
    return dict(
        status='measured',
        free=free,
        costs=expected,
        preference=preference(together['a'], together['b']),
        local=dict(nodes=len(span), within=inside, **arm['direct'], other=other),
    )


def _witnesses(graph):
    return dict(
        nodes={n['id']: [n['component_id'], n['witness_nm']] for n in graph['nodes']},
        patches={p['id']: p['witness_nm'] for p in graph['patches'] if p['on_hull']},
        openings=graph['openings'],
    )


@attributed('dfnd', route='benchlab')
def measure(name: str) -> dict:
    """Measure both arms on this mesh without consulting either window label."""
    base, model = models(name)
    small = native_data(base, backend='python')
    large = small.at_probe(
        puw.quantity(float(model.probe), 'nm'), backend='python', workers=1
    )
    _check_model(large, model)
    walk = branch._on_mesh(base, model, small, large)
    edges = prior._counts(walk['edges'])
    return dict(
        walk=walk,
        analysis={k: _analyze(edges, v) for k, v in walk['arms'].items()},
        witnesses={
            'open': _witnesses(small.dfn.region_graph),
            'selection': _witnesses(large.dfn.region_graph),
        },
    )


def check_baseline(result: dict) -> None:
    """Require exact reproduction of the previous walks and cuts before transfer."""
    archived = _read(CASE / 'branch_attachment_v1.json.gz', prior.BRANCHES)['cuts'][
        'original_137'
    ]
    current = json.loads(json.dumps(result))
    original = prior.load_results()['chamber']
    for k in ('name', 'protocol_sha256', 'scientific_attribution'):
        del archived[k]
    if archived != current['walk']:
        raise ArithmeticError('Baseline walk changed')
    for arm, record in current['analysis'].items():
        old = original['arms'][arm]
        cost = old['exploratory_cost']
        if any(record['free'][key] != old[key] for key in cuts.METHODS) or record[
            'costs'
        ] != dict(a=cost['a'], b=cost['b'], free=old['cut']['capacity']):
            raise ArithmeticError('Baseline graph comparison changed')


def run() -> dict:
    """Compare the five registered meshes in the same order on one worker."""
    original = measure('original')
    check_baseline(original)
    rows = {'original': original}
    for name in spec()['single_insertions']:
        rows[name] = measure(name)
    return dict(
        schema='topomt.benchlab.branch-mesh-results/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        parent_branches_sha256=prior.BRANCHES,
        parent_cuts_sha256=prior.RESULTS,
        cases=rows,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, run())
