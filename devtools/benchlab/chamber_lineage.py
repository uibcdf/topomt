"""Predict chamber remnants and open supports before revealing spatial references."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab.channel_junction_extent import extent
from devtools.benchlab.four_window_chamber_reference import (
    CASE,
    INPUT_SHA,
    fixture,
    spec,
)
from devtools.benchlab.probe_access_volumes import native_data
from devtools.reference_validator.model import Model, point
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd._component_graph import _distances, _incidence
from topomt.dfnd.data import DFNDData

LINEAGE_INPUT = '6af7afc44f3a33de27f75f716c5993716c408267ba6f1ece752becacad407558'
LINEAGE_PROTOCOL = 'a6e8cfac13d7d0dc242c9da11b65e6dcc65452294ae6105e76fdbdb8673f65fe'
STATES = ('crossing', 'upper_cap', 'chamber')


def configuration() -> dict:
    """Verify the pre-observation protocol and the single-atom perturbation."""
    raw = (CASE / 'lineage_input_v1.json').read_bytes()
    cfg = json.loads(raw)
    if (
        sha256(raw).hexdigest() != LINEAGE_INPUT
        or sha256((CASE / 'lineage_protocol.md').read_bytes()).hexdigest()
        != LINEAGE_PROTOCOL
        or cfg['parent_input_sha256'] != INPUT_SHA
    ):
        raise ValueError('The registered lineage experiment has changed')
    return cfg


def model_for(state: str, radius: float) -> Model:
    """Build a source-indexed fixture at the specified probe radius in nm."""
    cfg = configuration()
    if state != cfg['transfer_state']:
        return fixture(state, radius)
    model = fixture('crossing', radius)
    center = point(cfg['changed_atom_center_nm'])
    if sum(a.center == center for a in model.atoms) != 1:
        raise ValueError('The specified cap must select exactly one source atom')
    return replace(
        model,
        atoms=tuple(
            replace(a, radius=Fraction(cfg['changed_atom_radius_nm']))
            if a.center == center
            else a
            for a in model.atoms
        ),
        source_sha256=LINEAGE_INPUT,
    )


class UnresolvedInclusion(ValueError):
    """The containing region of a free witness could not be established."""


def parent_pairs(
    smaller: DFNDData, larger: DFNDData, *, backend: Literal['python', 'rust']
) -> list[list[int]]:
    """Match local regions by a strict free witness on their common tetrahedron."""
    if (
        smaller.network is not larger.network
        or not smaller.dfn.query.probe_radius < larger.dfn.query.probe_radius
    ):
        raise ValueError('Inclusion requires one fixed mesh and increasing radii')
    small, large = smaller.dfn.region_graph, larger.dfn.region_graph
    if small is None or large is None:
        raise ValueError('Strict regional graphs are required')
    pairs = []
    for node in large['nodes']:
        witness = puw.quantity(list(map(Fraction, node['witness_nm'])), 'nm')
        found = locate_anchor(smaller, witness, backend=backend)
        candidates = [
            i
            for i in found['region_ids']
            if small['nodes'][i]['tetrahedron_id'] == node['tetrahedron_id']
        ]
        if found['fit'] != 'free' or len(candidates) != 1:
            raise UnresolvedInclusion(f'No unique parent for region {node["id"]}')
        pairs.append([node['id'], candidates[0]])
    mapping = dict(pairs)
    for component in large['components']:
        owners = {
            small['nodes'][mapping[i]]['component_id'] for i in component['region_ids']
        }
        if len(owners) != 1:
            raise UnresolvedInclusion(
                f'Multiple parents for component {component["id"]}'
            )
    return pairs


def open_supports(adjacency: dict, mouths: set, zone: set, footprints: dict) -> dict:
    """Select by junction overlap and keep both conventions for equidistant nodes."""
    matches = sorted(k for k, group in footprints.items() if zone & group)
    supports = {'junction': sorted(zone)}
    result = dict(matches=matches, chosen=None, supports=supports)
    if len(matches) != 1:
        return result
    chosen = matches[0]
    competing = mouths.union(*(g for k, g in footprints.items() if k != chosen))
    central = _distances(adjacency, footprints[chosen])
    other = _distances(adjacency, competing)
    ties = sorted(i for i in adjacency if central[i] == other[i])
    nearer = sorted(i for i in adjacency if central[i] < other[i])
    supports.update(
        footprint=sorted(footprints[chosen]),
        nearer=nearer,
        nearer_or_tied=sorted(nearer + ties),
    )
    return dict(result, chosen=chosen, ties=ties, competing=sorted(competing))


def _schedule(cuts, maps, adjacency, mouths, zone):
    open_ancestor = {i: i for i in adjacency}
    previous_owners = {}
    rows, selection = [], None
    for lower, upper in zip(cuts, cuts[1:]):
        radius = upper.dfn.query.probe_radius
        graph = upper.dfn.region_graph
        inclusion = maps[lower.dfn.query.probe_radius, radius]
        if 'unresolved' in inclusion:
            return dict(
                status='unresolved_inclusion',
                probe_nm=radius,
                reason=inclusion['unresolved'],
                selection=selection,
                rows=rows,
            )
        # Every footprint and later owner stays within the chosen open component.
        pairs = [(i, p) for i, p in inclusion['pairs'] if p in open_ancestor]
        open_ancestor = {i: open_ancestor[p] for i, p in pairs}
        components = []
        for component in graph['components']:
            members = set(component['region_ids'])
            if not members.intersection(open_ancestor):
                continue
            if not members <= open_ancestor.keys():
                return dict(
                    status='unresolved_inclusion',
                    probe_nm=radius,
                    reason=f'Component {component["id"]} has partial open ancestry',
                    selection=selection,
                    rows=rows,
                )
            components.append(component)
        if (
            selection is None
            and components
            and not any(c['opening_ids'] for c in components)
        ):
            footprints = {
                c['id']: {open_ancestor[i] for i in c['region_ids']} for c in components
            }
            selection = open_supports(adjacency, mouths, zone, footprints)
            selection.update(
                probe_nm=radius,
                footprints={k: sorted(g) for k, g in footprints.items()},
            )
            if selection['chosen'] is None:
                return dict(
                    status='ambiguous_or_missing_remnant',
                    selection=selection,
                    rows=rows,
                )
            previous_owners = {i: c['id'] for c in components for i in c['region_ids']}
        elif selection is not None:
            previous_owners = {i: previous_owners[p] for i, p in pairs}
        if selection is not None:
            chosen_ids = [
                c['id']
                for c in components
                if {previous_owners[i] for i in c['region_ids']}
                == {selection['chosen']}
            ]
            rows.append(dict(probe_nm=radius, chosen_ids=chosen_ids))
    return dict(
        status='selected' if selection else 'no_sealed_remnant',
        selection=selection,
        rows=rows,
    )


@attributed('dfnd', route='benchlab')
def predict(state: str, *, backend: Literal['python', 'rust']) -> dict:
    """Apply the fixed graph rules to both probe schedules without spatial landmarks."""
    cfg = configuration()
    radii = sorted(set(spec()['probe_radii_nm'] + cfg['extra_probe_radii_nm']))
    model = model_for(state, radii[0])
    base = native_data(model, backend=backend)
    cuts = {radii[0]: base}
    for r in radii[1:]:
        cuts[r] = base.at_probe(puw.quantity(r, 'nm'), backend=backend, workers=1)
    summary = []
    for radius, data in cuts.items():
        graph = data.dfn.region_graph
        assert graph is not None
        summary.append(
            dict(
                probe_nm=radius,
                result_key=data.dfn.parameters['result_key'],
                regions=len(graph['nodes']),
                components=len(graph['components']),
                openings=len(graph['openings']),
            )
        )
    graph = base.dfn.region_graph
    assert graph is not None
    if len(graph['components']) != 1 or len(graph['openings']) != 4:
        return dict(status='missing_open_component', cuts=summary)
    adjacency, _, mouths = _incidence(graph, graph['components'][0])
    band = extent(adjacency, mouths)['initial']
    if band is None or len(band['zones']) != 1:
        return dict(status='missing_or_ambiguous_zone', cuts=summary)
    zone = set(band['zones'][0])
    schedules = dict(
        full=radii, coarse=[r for r in radii if r != cfg['omit_for_coarse_schedule_nm']]
    )
    maps: dict[tuple, dict] = {}
    for schedule in schedules.values():
        for lo, hi in zip(schedule, schedule[1:]):
            if (lo, hi) not in maps:
                try:
                    maps[lo, hi] = dict(
                        pairs=parent_pairs(cuts[lo], cuts[hi], backend=backend)
                    )
                except UnresolvedInclusion as error:
                    maps[lo, hi] = dict(unresolved=str(error))
    return dict(
        status='measured',
        open_model_sha256=model.digest,
        cuts=summary,
        inclusions=[
            dict(smaller_nm=a, larger_nm=b, **v) for (a, b), v in sorted(maps.items())
        ],
        schedules={
            name: _schedule(
                [cuts[r] for r in radii_used],
                maps,
                adjacency,
                set.union(*mouths.values()),
                zone,
            )
            for name, radii_used in schedules.items()
        },
    )


def predictions() -> dict:
    """Run both strict backends and retain their independent receipts."""
    states = {}
    for state in STATES:
        py = predict(state, backend='python')
        rs = predict(state, backend='rust')
        py_credit = py.pop('scientific_attribution', None)
        rs_credit = rs.pop('scientific_attribution', None)
        if py != rs:
            raise ValueError(f'Python and Rust predictions differ for {state}')
        states[state] = dict(
            **py, scientific_attribution=dict(python=py_credit, rust=rs_credit)
        )
    return dict(
        schema='topomt.benchlab.chamber-lineage-predictions/1',
        input_sha256=LINEAGE_INPUT,
        protocol_sha256=LINEAGE_PROTOCOL,
        states=states,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    raw = json.dumps(predictions(), sort_keys=True, separators=(',', ':')).encode()
    args.output.write_bytes(gzip.compress(raw, mtime=0))
