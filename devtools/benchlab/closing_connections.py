"""Follow the frozen chamber and competing connections across probe radii."""

import argparse
import logging
from fractions import Fraction
from hashlib import sha256
from itertools import chain
from math import ceil
from pathlib import Path
from typing import Literal

from devtools.benchlab.chamber_lineage import UnresolvedInclusion, parent_pairs
from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.component_scoped_lineage import CONTROLS
from devtools.benchlab.geometric_vote_evaluation import PREDICTIONS as BASELINE
from devtools.benchlab.geometric_votes import CASE, _write, held_out
from devtools.benchlab.offset_window import model
from devtools.benchlab.probe_access_volumes import native_data
from devtools.reference_validator.model import Model
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._component_graph import _incidence, _partition

PROTOCOL = 'adf62b7e41772607c5be1dd8358353b0f413478701d39d71370440db4b522fae'
STEP = Fraction(1, 1024)
logger = logging.getLogger(__name__)


class UnresolvedSweep(ValueError):
    """A sampled connection cannot be traced consistently to the open cut."""


def source_model(state: str, radius: float) -> Model:
    """Recover a frozen structure at the requested probe radius."""
    if state == 'held_out':
        return held_out(radius)
    fixtures = {name: fixture for name, fixture, _, _ in CONTROLS}
    return fixtures.get(state, model)(state, radius)


def _radii(start: float, stop: float) -> list[float]:
    lower, upper = Fraction(start), Fraction(stop)
    return [
        *(float(lower + i * STEP) for i in range(ceil((upper - lower) / STEP))),
        stop,
    ]


def _cut_evidence(graph, parents, members, chamber, competing) -> dict:
    result: dict[str, set] = {
        key: set() for key in ('survives', 'chamber', 'competing', 'edges')
    }
    for component in graph['components']:
        origins = {parents[i] for i in component['region_ids']}
        if origins.isdisjoint(members):
            continue
        if not origins <= members:
            raise UnresolvedSweep('A component mixes distinct open ancestors')
        result['survives'].update(origins)
        if origins & chamber:
            result['chamber'].update(origins)
        if origins & competing:
            result['competing'].update(origins)
    for record in chain(graph['patches'], graph['seams']):
        ids = record['region_ids']
        if len(ids) != 2:
            continue
        a, b = sorted(parents[i] for i in ids)
        if a != b and a in members and b in members:
            result['edges'].add((a, b))
    return result


def _brackets(samples) -> dict:
    previous_radius, previous = samples[0]
    bounds = {}
    for radius, present in samples[1:]:
        if present - previous:
            raise UnresolvedSweep(
                f'Events reappeared or had no open ancestor at {radius}: {sorted(present - previous)}'
            )
        for item in previous - present:
            bounds[item] = [previous_radius, radius]
        previous_radius, previous = radius, present
    bounds.update((item, [previous_radius, None]) for item in previous)
    return bounds


def _additions(baseline, chamber, competing) -> list[int]:
    return sorted(
        i
        for i, (last_pass, _) in chamber.items()
        if i not in baseline
        and competing[i][1] is not None
        and last_pass > competing[i][1]
    )


@attributed('dfnd', route='benchlab')
def _observe(
    source: Model, frozen: dict, *, backend: Literal['python', 'rust']
) -> dict:
    cuts = frozen['cuts']
    base = native_data(source, backend=backend)
    graph = base.dfn.region_graph
    assert graph is not None
    component = next(
        c for c in graph['components'] if c['id'] == frozen['open_component_id']
    )
    adjacency, edges, _ = _incidence(graph, component)
    members = set(adjacency)
    selection = frozen['lineage']['selection']
    chamber = set(selection['supports']['footprint'])
    competing = set(selection['competing'])
    start, stop = [cut['probe_nm'] for cut in cuts[:2]]
    if stop != selection['probe_nm']:
        raise ValueError('The sweep endpoint must be the frozen sealed cut')
    samples: dict[str, list] = {
        key: [] for key in ('survives', 'chamber', 'competing', 'edges')
    }
    summary = []
    try:
        for radius in _radii(start, stop):
            current = (
                base
                if radius == start
                else base.at_probe(
                    puw.quantity(radius, 'nm'), backend=backend, workers=1
                )
            )
            current_graph = current.dfn.region_graph
            assert current_graph is not None
            key = current.dfn.parameters['result_key']
            if radius == start:
                if key != cuts[0]['result_key']:
                    raise ValueError(
                        'The open graph differs from the frozen prediction'
                    )
                parents = {n['id']: n['id'] for n in graph['nodes']}
            else:
                if radius == stop and key != cuts[1]['result_key']:
                    raise ValueError(
                        'The sealed graph differs from the frozen prediction'
                    )
                parents = {
                    child: parent
                    for child, parent in parent_pairs(base, current, backend=backend)
                }
            evidence = _cut_evidence(
                current_graph, parents, members, chamber, competing
            )
            for name, items in evidence.items():
                samples[name].append((radius, items))
            summary.append(
                dict(
                    probe_nm=radius,
                    result_key=key,
                    wet_regions=len(current_graph['nodes']),
                    wet_components=len(current_graph['components']),
                )
            )
        if (
            any(
                samples[name][0][1] != members
                for name in ('survives', 'chamber', 'competing')
            )
            or samples['edges'][0][1] != edges.keys()
        ):
            raise ValueError('Initial sweep evidence must reproduce the open graph')
        brackets = {name: _brackets(rows) for name, rows in samples.items()}
    except (UnresolvedInclusion, UnresolvedSweep) as error:
        return dict(status='unresolved', reason=str(error), cuts=summary)
    initial = set(frozen['supports']['relative_or_tied'])
    added = _additions(initial, brackets['chamber'], brackets['competing'])
    candidate = sorted(initial.union(added))
    return dict(
        status='measured',
        cuts=summary,
        regions={
            i: {
                name: brackets[name][i] for name in ('survives', 'chamber', 'competing')
            }
            for i in sorted(members)
        },
        edges=[
            dict(regions=list(pair), bracket=brackets['edges'][pair]) for pair in edges
        ],
        added=added,
        selected=candidate,
        connected_groups=_partition(adjacency, candidate),
    )


def predict(backend: Literal['both', 'python', 'rust'] = 'both') -> dict:
    """Freeze the sweep receipts before scoring against the physical box."""
    if (
        sha256((CASE / 'closing_connections_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The closing connection protocol has changed')
    frozen = _read('geometric_votes_predictions_v1.json.gz', BASELINE)['states']
    modes: tuple[Literal['python', 'rust'], ...] = (
        ('python', 'rust') if backend == 'both' else (backend,)
    )
    results = {}
    for state, prior in frozen.items():
        if prior['status'] != 'selected':
            raise ValueError(
                f'The registered sweep requires a selected chamber for {state}'
            )
        source = source_model(state, prior['cuts'][0]['probe_nm'])
        rows = {mode: _observe(source, prior, backend=mode) for mode in modes}
        receipts = {
            mode: row.pop('scientific_attribution', None) for mode, row in rows.items()
        }
        first = rows[modes[0]]
        if any(row != first for row in rows.values()):
            results[state] = dict(status='backend_disagreement', outcomes=rows)
        else:
            results[state] = first
        results[state]['scientific_attribution'] = receipts
        logger.info('%s: %s', state, results[state]['status'])
    return dict(
        schema='topomt.benchlab.closing-connections.predictions/1',
        baseline_sha256=BASELINE,
        protocol_sha256=PROTOCOL,
        probe_step_nm=str(STEP),
        backends=list(modes),
        states=results,
    )


if __name__ == '__main__':
    logger.setLevel(logging.INFO)
    logger.addHandler(logging.StreamHandler())
    logger.propagate = False
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('both', 'python', 'rust'), default='both')
    args = parser.parse_args()
    _write(args.output, predict(args.backend))
