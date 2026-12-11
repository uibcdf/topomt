"""Refine touching sampled closure intervals once on the frozen cases."""

import argparse
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab.chamber_lineage import UnresolvedInclusion, parent_pairs
from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.closing_connections import (
    BASELINE,
    CASE,
    UnresolvedSweep,
    _additions,
    _cut_evidence,
    source_model,
)
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import native_data
from devtools.reference_validator.model import Model
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._component_graph import _incidence, _partition

COARSE = 'ff32686a13811a8fd19d0e20dfe1b487409b2a2a9b4fd79385e287b570d2301b'
PROTOCOL = 'fc7b88eb1984e14dbd2f6cd3b493b8917553b9e612ce40fe232f6f7518e6eb47'
EVENTS = ('survives', 'chamber', 'competing')


def _touching(regions: dict, baseline: list[int]) -> list[int]:
    return sorted(
        int(i)
        for i, row in regions.items()
        if int(i) not in baseline and row['chamber'][0] == row['competing'][1]
    )


def _midpoints(regions: dict, targets: list[int]) -> list[float]:
    return sorted(
        {
            (lo + hi) / 2
            for i in targets
            for lo, hi in (regions[str(i)]['chamber'], regions[str(i)]['competing'])
            if hi is not None
        }
    )


def _tighten(brackets: dict, samples: list) -> dict:
    out = {i: list(pair) for i, pair in brackets.items()}
    for radius, present in samples:
        if present - out.keys():
            raise UnresolvedSweep('A refined sample contradicts the open inventory')
        for item, (lower, upper) in out.items():
            if item in present:
                if upper is not None and radius >= upper:
                    raise UnresolvedSweep(
                        f'A refined passage for {item} contradicts its absent sample'
                    )
                out[item][0] = max(lower, radius)
            else:
                if radius <= lower:
                    raise UnresolvedSweep(
                        f'A refined absence for {item} contradicts its passing sample'
                    )
                out[item][1] = radius if upper is None else min(upper, radius)
    return out


@attributed('dfnd', route='benchlab')
def _observe(
    source: Model,
    prior: dict,
    coarse: dict,
    targets: list[int],
    *,
    backend: Literal['python', 'rust'],
) -> dict:
    base = native_data(source, backend=backend)
    if base.dfn.parameters['result_key'] != prior['cuts'][0]['result_key']:
        raise ValueError('The refinement must reuse the frozen open graph')
    graph = base.dfn.region_graph
    assert graph is not None
    component = next(
        c for c in graph['components'] if c['id'] == prior['open_component_id']
    )
    adjacency, _, _ = _incidence(graph, component)
    members = set(adjacency)
    selection = prior['lineage']['selection']
    chamber = set(selection['supports']['footprint'])
    competing = set(selection['competing'])
    old_regions = coarse['regions']
    old_cuts = {c['probe_nm']: c for c in coarse['cuts']}
    measurements: dict[str, list] = {k: [] for k in (*EVENTS, 'edges')}
    new_cuts = []
    try:
        for radius in _midpoints(old_regions, targets):
            if radius in old_cuts:
                raise ValueError('A refinement midpoint must be a new sample')
            at = base.at_probe(puw.quantity(radius, 'nm'), backend=backend, workers=1)
            current = at.dfn.region_graph
            assert current is not None
            parents = {
                child: parent
                for child, parent in parent_pairs(base, at, backend=backend)
            }
            for key, present in _cut_evidence(
                current, parents, members, chamber, competing
            ).items():
                measurements[key].append((radius, present))
            new_cuts.append(
                dict(
                    probe_nm=radius,
                    result_key=at.dfn.parameters['result_key'],
                    wet_regions=len(current['nodes']),
                    wet_components=len(current['components']),
                )
            )
        regions = {
            event: _tighten(
                {int(i): record[event] for i, record in old_regions.items()},
                measurements[event],
            )
            for event in EVENTS
        }
        edges = _tighten(
            {tuple(e['regions']): e['bracket'] for e in coarse['edges']},
            measurements['edges'],
        )
    except (UnresolvedInclusion, UnresolvedSweep) as error:
        return dict(
            status='unresolved', reason=str(error), targets=targets, added_cuts=new_cuts
        )
    baseline = set(prior['supports']['relative_or_tied'])
    additions = _additions(baseline, regions['chamber'], regions['competing'])
    chosen = sorted(baseline.union(additions))
    return dict(
        status='measured',
        targets=targets,
        added_cuts=new_cuts,
        cuts=sorted([*old_cuts.values(), *new_cuts], key=lambda c: c['probe_nm']),
        regions={
            i: {name: regions[name][i] for name in EVENTS} for i in sorted(members)
        },
        edges=[
            dict(regions=list(pair), bracket=interval)
            for pair, interval in sorted(edges.items())
        ],
        added=additions,
        selected=chosen,
        connected_groups=_partition(adjacency, chosen),
    )


def refine_case(source: Model, prior: dict, coarse: dict) -> dict:
    """Apply the same registered midpoint rule to one frozen open result."""
    if coarse['status'] != 'measured':
        return coarse
    targets = _touching(coarse['regions'], prior['supports']['relative_or_tied'])
    if not targets:
        return dict(coarse, targets=[], added_cuts=[])
    python = _observe(source, prior, coarse, targets, backend='python')
    rust = _observe(source, prior, coarse, targets, backend='rust')
    receipts = dict(
        coarse=coarse.get('scientific_attribution'),
        python=python.pop('scientific_attribution', None),
        rust=rust.pop('scientific_attribution', None),
    )
    if python != rust:
        result = dict(
            status='backend_disagreement', outcomes=dict(python=python, rust=rust)
        )
    else:
        result = python
    return dict(result, scientific_attribution=receipts)


def refine() -> dict:
    """Freeze both-backend predictions at the registered midpoint cuts."""
    if (
        sha256(
            (CASE / 'closing_connections_refinement_protocol.md').read_bytes()
        ).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The midpoint protocol has changed')
    coarse = _read('closing_connections_predictions_v1.json.gz', COARSE)
    if coarse['baseline_sha256'] != BASELINE or coarse['backends'] != [
        'python',
        'rust',
    ]:
        raise ValueError('Refinement requires the frozen two-backend sweep')
    prior = _read('geometric_votes_predictions_v1.json.gz', BASELINE)['states']
    results = {
        state: refine_case(
            source_model(state, prior[state]['cuts'][0]['probe_nm']), prior[state], row
        )
        for state, row in coarse['states'].items()
    }
    return dict(
        schema='topomt.benchlab.closing-connections.refinement/1',
        coarse_predictions_sha256=COARSE,
        baseline_sha256=BASELINE,
        protocol_sha256=PROTOCOL,
        backends=['python', 'rust'],
        states=results,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, refine())
