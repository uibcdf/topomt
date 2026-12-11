"""Bisect survival and both connection losses on the frozen two-window chamber."""

import argparse
import gzip
import json
from collections.abc import Callable
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab.chamber_lineage import UnresolvedInclusion, parent_pairs
from devtools.benchlab.closing_connection_refinement import EVENTS, _tighten
from devtools.benchlab.closing_connections import UnresolvedSweep, _cut_evidence
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.two_offset_window_evaluation import PREDICTIONS as PARENT
from devtools.benchlab.two_offset_window_evaluation import _predictions
from devtools.benchlab.two_offset_windows import CASE, model
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd.data import DFNDData

PROTOCOL = 'ecd30286b8d25e923db61bfae8c1512095488e3b6e53157a8f9cd4c65549e846'
PHYSICAL_ROLES = '73ffc374d1b610feb60a45b94c9db973799f6336d6b4f6120ea4ea029e803384'
TARGETS = {18: 28, 43: 46, 45: 47}
WIDTH = 2.0**-20


def _bisect(brackets: dict, sample: Callable[[float], set]) -> dict:
    """Shrink finite monotone brackets and keep right-censored events explicit."""
    seen = set()
    while True:
        midpoints = {
            (lo + hi) / 2
            for lo, hi in brackets.values()
            if hi is not None and hi - lo > WIDTH
        }
        if not midpoints:
            return brackets
        # A midpoint selected for one event can also tighten any other event.
        for radius in sorted(midpoints):
            if radius in seen:
                raise UnresolvedSweep('A finite bracket did not shrink')
            brackets = _tighten(brackets, [(radius, sample(radius))])
            seen.add(radius)


def _original_members(base: DFNDData, prior: dict) -> set[int]:
    graph = base.dfn.region_graph
    assert graph is not None
    return set(
        next(
            c['region_ids']
            for c in graph['components']
            if c['id'] == prior['open_component_id']
        )
    )


def _snapshot(
    base: DFNDData, prior: dict, probe: float, *, backend: Literal['python', 'rust']
) -> tuple[DFNDData, dict, dict]:
    at = base.at_probe(puw.quantity(probe, 'nm'), backend=backend, workers=1)
    current = at.dfn.region_graph
    assert current is not None
    parents = {
        child: parent for child, parent in parent_pairs(base, at, backend=backend)
    }
    selection = prior['lineage']['selection']
    evidence = _cut_evidence(
        current,
        parents,
        _original_members(base, prior),
        set(selection['supports']['footprint']),
        set(selection['competing']),
    )
    return at, parents, evidence


@attributed('dfnd', route='benchlab')
def _observe(prior: dict, coarse: dict, *, backend: Literal['python', 'rust']) -> dict:
    base = native_data(model(prior['cuts'][0]['probe_nm']), backend=backend)
    if base.dfn.parameters['result_key'] != prior['cuts'][0]['result_key']:
        raise ValueError('The sweep must start with the frozen open graph')
    tracked = set(TARGETS).union(TARGETS.values())
    archived = coarse['regions']
    prerequisites = {
        (event, i): archived[str(i)][event] for event in EVENTS for i in tracked
    }
    samples = []

    def sample(radius: float) -> set:
        at, _, evidence = _snapshot(base, prior, radius, backend=backend)
        selectors = {name: sorted(tracked & evidence[name]) for name in EVENTS}
        samples.append(
            dict(
                probe_nm=radius,
                result_key=at.dfn.parameters['result_key'],
                **selectors,
            )
        )
        return {(name, i) for name, selected in selectors.items() for i in selected}

    try:
        brackets = _bisect(prerequisites, sample)
    except (UnresolvedInclusion, UnresolvedSweep) as error:
        return dict(status='unresolved', reason=str(error), samples=samples)
    return dict(
        status='measured',
        intervals={
            i: {event: brackets[event, i] for event in EVENTS} for i in sorted(tracked)
        },
        samples=sorted(samples, key=lambda x: x['probe_nm']),
    )


def predict() -> dict:
    """Record and compare both-backend estimates before the independent checks."""
    if (
        sha256((CASE / 'event_resolution_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The event resolution protocol has changed')
    recorded = _predictions()
    raw = (CASE / 'bounded_scores_v1.json.gz').read_bytes()
    if sha256(raw).hexdigest() != PHYSICAL_ROLES:
        raise ValueError('The physical roles must come from the frozen box evaluation')
    roles = json.loads(gzip.decompress(raw))['regional_limit']['regions']
    if any(roles[str(i)]['location'] != 'arm' for i in TARGETS.values()):
        raise ValueError(
            'A registered control is not entirely outside the reference box'
        )
    python = _observe(recorded['baseline'], recorded['sweep'], backend='python')
    rust = _observe(recorded['baseline'], recorded['sweep'], backend='rust')
    receipts = dict(
        python=python.pop('scientific_attribution', None),
        rust=rust.pop('scientific_attribution', None),
    )
    evidence = (
        python
        if python == rust
        else dict(
            status='backend_disagreement', outcomes=dict(python=python, rust=rust)
        )
    )
    return dict(
        schema='topomt.benchlab.two-offset-events/1',
        parent_predictions_sha256=PARENT,
        physical_roles_sha256=PHYSICAL_ROLES,
        protocol_sha256=PROTOCOL,
        tolerance_nm=WIDTH,
        target_to_control=TARGETS,
        scientific_attribution=receipts,
        **evidence,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, predict())
