"""Independently verify the hull memberships at the shared sampled endpoints."""

import argparse
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction
from pathlib import Path

from devtools.benchlab.chamber_lineage import parent_pairs
from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.closing_connection_evaluation import REFINED
from devtools.benchlab.closing_connection_refinement import COARSE, PROTOCOL
from devtools.benchlab.closing_connections import BASELINE, _cut_evidence, source_model
from devtools.benchlab.elbow_evaluation import landmarks as elbow_landmarks
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.offset_window_evaluation import _open_component_receiving
from devtools.benchlab.probe_access_volumes import native_data
from devtools.reference_validator.model import Box, Model
from topomt import pyunitwizard as puw


def check_endpoint(
    open_source: Model, box: Box, prior: dict, cut: dict, targets: list[int]
) -> dict:
    """Check the frozen shared endpoint against independently enumerated regions."""
    radius = cut['probe_nm']
    source = replace(open_source, probe=Fraction(radius))
    base = native_data(open_source, backend='python')
    at = base.at_probe(puw.quantity(radius, 'nm'), backend='python', workers=1)
    if (
        base.dfn.parameters['result_key'] != prior['cuts'][0]['result_key']
        or at.dfn.parameters['result_key'] != cut['result_key']
    ):
        raise ValueError('The reference must receive the frozen source and cut')
    hull = _measure(source, {})
    checked = _open_component_receiving(source, box, at, hull)
    if not checked['all_components_match']:
        return dict(cut=cut, status='unresolved_physical_membership', receiving=checked)
    parents = {
        child: parent for child, parent in parent_pairs(base, at, backend='python')
    }
    graph = at.dfn.region_graph
    original = base.dfn.region_graph
    assert graph is not None and original is not None
    members = set(
        next(
            c['region_ids']
            for c in original['components']
            if c['id'] == prior['open_component_id']
        )
    )
    selection = prior['lineage']['selection']
    chamber = set(selection['supports']['footprint'])
    competitors = set(selection['competing'])
    evidence = _cut_evidence(graph, parents, members, chamber, competitors)
    mapped = {m['component_id']: m['reference_region'] for m in checked['matches']}
    physical: dict[int, set[str]] = defaultdict(set)
    for node in graph['nodes']:
        physical[parents[node['id']]].add(mapped[node['component_id']])
    central = set().union(*(physical[i] for i in chamber))
    other = set().union(*(physical[i] for i in competitors))
    observations = {
        i: dict(
            component_ids=sorted(physical[i]),
            chamber_ids=sorted(physical[i] & central),
            competitor_ids=sorted(physical[i] & other),
            agrees=(
                bool(physical[i] & central) == (i in evidence['chamber'])
                and bool(physical[i] & other) == (i in evidence['competing'])
            ),
        )
        for i in targets
    }
    return dict(
        status='checked',
        cut=cut,
        model_sha256=source.digest,
        topology_sha256=hull['topology_sha256'],
        receiving=checked,
        targets=observations,
    )


def reference() -> dict:
    """Check each original touching endpoint after freezing the refinement."""
    refined = _read('closing_connections_refined_v1.json.gz', REFINED)
    coarse = _read('closing_connections_predictions_v1.json.gz', COARSE)
    if (
        refined['coarse_predictions_sha256'],
        refined['baseline_sha256'],
        refined['protocol_sha256'],
    ) != (COARSE, BASELINE, PROTOCOL):
        raise ValueError('The physical check requires the registered refinement')
    prior = _read('geometric_votes_predictions_v1.json.gz', BASELINE)['states']
    states = {}
    for state, row in refined['states'].items():
        targets = row.get('targets', [])
        if not targets:
            continue
        old = coarse['states'][state]
        query: dict[float, list[int]] = defaultdict(list)
        for i in targets:
            query[old['regions'][str(i)]['competing'][1]].append(i)
        by_radius = {c['probe_nm']: c for c in old['cuts']}
        source = source_model(state, prior[state]['cuts'][0]['probe_nm'])
        box, _, _ = (
            elbow_landmarks(state)
            if state in ('far_elbow', 'near_elbow')
            else landmarks(
                'moved_neck' if state == 'moved_neck' else 'long_arm', source
            )
        )
        states[state] = [
            check_endpoint(source, box, prior[state], by_radius[r], ids)
            for r, ids in sorted(query.items())
        ]
    return dict(
        schema='topomt.benchlab.closing-connections.physical-check/1',
        refined_sha256=REFINED,
        coarse_sha256=COARSE,
        states=states,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, reference())
