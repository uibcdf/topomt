"""Independently check the separation witnesses, faces and local occupancy."""

import argparse
import gzip
import json
from collections import defaultdict, deque
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.closing_connection_reference import check_endpoint
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.tetrahedron_connectivity import _boundary_count
from devtools.benchlab.two_offset_events import PROTOCOL, TARGETS, _snapshot
from devtools.benchlab.two_offset_window_evaluation import _predictions
from devtools.benchlab.two_offset_windows import CASE, model
from devtools.reference_validator.model import Model, Tetrahedron, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import point_is_free

PREDICTIONS = '6f35167ed0eb9ae2e8c47672a694c6286d0630bfce0331a26114903b1debf932'


def _separations(samples: list[dict]) -> tuple[dict, dict]:
    first: dict = {'chamber': {}, 'competing': {}}
    visits: dict[float, dict] = {}
    for cut in sorted(samples, key=lambda c: c['probe_nm']):
        r = cut['probe_nm']
        for side, opponent in [('chamber', 'competing'), ('competing', 'chamber')]:
            alone = (set(cut[side]) - set(cut[opponent])) & set(cut['survives'])
            for i in sorted(alone - first[side].keys()):
                first[side][i] = r
                group = visits.setdefault(r, dict(cut=cut, targets=[]))
                group['targets'].append(i)
    return first, visits


def _local_checker(source: Model, corners: tuple) -> CheckedTopology:
    local = replace(source, domain=Tetrahedron(corners))
    return CheckedTopology(local, topology_certificate(local))


def _locations(checker: CheckedTopology, witnesses: dict) -> dict:
    result = checker.query_anchors(anchors=witnesses, pairs=[])
    return {
        int(i): loc['region_id']
        for i, loc in result['locations'].items()
        if loc['point_state'] == 'free'
    }


def _checked_local(checker: CheckedTopology, witnesses: dict) -> dict:
    found = _locations(checker, witnesses)
    if (
        len(witnesses) != len(found)
        or len(set(found.values())) != len(found)
        or (len(found) != checker.result['n_components'])
    ):
        raise ValueError(
            'Native local witnesses must cover the independent regions once'
        )
    return found


def _witnesses(graph: dict, tetrahedron_id: int) -> dict:
    return {
        str(i['id']): point(list(map(Fraction, i['witness_nm'])))
        for i in graph['nodes']
        if i['tetrahedron_id'] == tetrahedron_id
    }


def _direct_faces(graph: dict, parents: dict, target: int, sides: dict) -> dict:
    faces: dict[str, list] = {side: [] for side in sides}
    for patch in graph['patches']:
        if len(patch['region_ids']) != 2:
            continue
        pair = {parents[i] for i in patch['region_ids']}
        if target not in pair:
            continue
        for side, seeds in sides.items():
            if (pair - {target}) & seeds:
                faces[side].append(patch)
    return faces


def _shortest_route(adjacency: dict, starts: set, goals: set, blocked: set) -> list:
    pending = deque(sorted(starts - blocked))
    came_from: dict[int, int | None] = dict.fromkeys(pending)
    while pending:
        i = pending.popleft()
        if i in goals:
            path = [i]
            while (previous := came_from[path[-1]]) is not None:
                path.append(previous)
            return path[::-1]
        for j in sorted(adjacency[i] - blocked - came_from.keys()):
            came_from[j] = i
            pending.append(j)
    return []


def _routes(graph: dict, parents: dict, target: int, sides: dict) -> dict:
    adjacency: dict[int, set[int]] = defaultdict(set)
    for edge in [*graph['patches'], *graph['seams']]:
        if len(edge['region_ids']) == 2:
            a, b = edge['region_ids']
            adjacency[a].add(b)
            adjacency[b].add(a)
    starts = {j for j, i in parents.items() if i == target}
    seeds = {
        side: {j for j, i in parents.items() if i in origins}
        for side, origins in sides.items()
    }
    result = {}
    for side, other in [('chamber', 'competing'), ('competing', 'chamber')]:
        result[side] = {
            name: [{'region': j, 'open_ancestor': parents[j]} for j in path]
            for name, path in (
                ('shortest', _shortest_route(adjacency, starts, seeds[side], set())),
                (
                    'without_other_seeds',
                    _shortest_route(adjacency, starts, seeds[side], seeds[other]),
                ),
            )
        }
    return result


def _occupancy_and_faces(prior: dict, intervals: dict, targets: set[int]) -> dict:
    base_source = model(prior['cuts'][0]['probe_nm'])
    base = native_data(base_source, backend='python')
    original = base.dfn.region_graph
    assert original is not None
    if base.dfn.parameters['result_key'] != prior['cuts'][0]['result_key']:
        raise ValueError('The local checks must start with the frozen open graph')
    centers = {atom.source_id: atom.center for atom in base_source.atoms}
    selection = prior['lineage']['selection']
    sides = dict(
        chamber=set(selection['supports']['footprint']),
        competing=set(selection['competing']),
    )
    snapshots = {}
    records = {}
    for i in sorted(targets):
        lower, upper = intervals[str(i)]['survives']
        t = original['nodes'][i]['tetrahedron_id']
        ids = original['cells'][t]['atom_indices']
        corners = tuple(centers[j] for j in ids)
        original_check = _local_checker(base_source, corners)
        original_local = _checked_local(original_check, _witnesses(original, t))
        local = []
        passage = {}
        routes = {}
        sources = [replace(base_source, probe=Fraction(r)) for r in (lower, upper)]
        for label, source in zip(('passing', 'absent'), sources, strict=True):
            radius = float(source.probe)
            if radius not in snapshots:
                snapshots[radius] = _snapshot(base, prior, radius, backend='python')
            at, parents, evidence = snapshots[radius]
            current = at.dfn.region_graph
            assert current is not None
            witnesses = _witnesses(current, t)
            checked = _local_checker(source, corners)
            current_local = _checked_local(checked, witnesses)
            current_in_original = _locations(original_check, witnesses)
            if set(current_in_original) != set(current_local) or any(
                current_in_original[j] != original_local[parents[j]]
                for j in current_local
            ):
                raise ValueError('Local survival must preserve independent ancestry')
            descendants = sorted(
                j for j, old in current_in_original.items() if old == original_local[i]
            )
            if bool(descendants) != (i in evidence['survives']):
                raise ValueError(
                    'Native and independently checked survival are inconsistent'
                )
            local.append(
                dict(
                    probe_nm=radius,
                    native_cut=at.dfn.parameters['result_key'],
                    independent_region_count=len(current_local),
                    surviving_target_descendants=descendants,
                    local_certificate=checked.result['certificate_sha256'],
                )
            )
            if label == 'passing':
                routes = _routes(current, parents, i, sides)
                for side, patches in _direct_faces(current, parents, i, sides).items():
                    passage[side] = [
                        dict(
                            atoms=p['atom_indices'],
                            native_regions=p['region_ids'],
                            open_ancestors=sorted(parents[j] for j in p['region_ids']),
                            strict_witness=point_is_free(
                                source, point(list(map(Fraction, p['witness_nm'])))
                            ),
                            whole_face_region_counts=[
                                _boundary_count(
                                    [tuple(centers[j] for j in p['atom_indices'])],
                                    m.atoms,
                                    m.probe,
                                )
                                for m in sources
                            ],
                        )
                        for p in patches
                    ]
        opening_faces = _direct_faces(
            original, {n['id']: n['id'] for n in original['nodes']}, i, sides
        )
        direct_losses = []
        earlier = intervals[str(TARGETS[i])]['chamber']
        for side, patches in opening_faces.items():
            late = {tuple(p['atoms']) for p in passage[side]}
            for p in patches:
                face = tuple(p['atom_indices'])
                if face not in late:
                    direct_losses.append(
                        dict(
                            side=side,
                            atoms=list(face),
                            probe_interval_nm=earlier,
                            whole_face_region_counts=[
                                _boundary_count(
                                    [tuple(centers[j] for j in face)],
                                    base_source.atoms,
                                    Fraction(r),
                                )
                                for r in earlier
                                if r is not None
                            ],
                        )
                    )
        records[i] = dict(
            tetrahedron=t,
            atoms=ids,
            original_checked_regions=len(original_local),
            local_checks=local,
            direct_routes=passage,
            current_paths=routes,
            earlier_direct_losses=direct_losses,
        )
    return records


def check() -> dict:
    """Check the registered witnesses and decide what the sampled order can explain."""
    raw = (CASE / 'events_v1.json.gz').read_bytes()
    if sha256(raw).hexdigest() != PREDICTIONS:
        raise ValueError('The native event brackets must be frozen before verification')
    events = json.loads(gzip.decompress(raw))
    if events['protocol_sha256'] != PROTOCOL:
        raise ValueError('The events must use the registered protocol')
    result = dict(
        schema='topomt.benchlab.two-offset-events.independent/1',
        predictions_sha256=PREDICTIONS,
        protocol_sha256=PROTOCOL,
        status=events['status'],
    )
    if events['status'] != 'measured':
        return result
    prior = _predictions()['baseline']
    source = model(prior['cuts'][0]['probe_nm'])
    box, _, _ = landmarks('long_arm', source)
    first, visits = _separations(events['samples'])
    independent = []
    for _, visit in sorted(visits.items()):
        targets = set(visit['targets'])
        targets.update(
            i for i, exterior in TARGETS.items() if exterior in visit['targets']
        )
        independent.append(
            check_endpoint(source, box, prior, visit['cut'], sorted(targets))
        )
    unresolved_order = (
        set(TARGETS) - first['chamber'].keys() - first['competing'].keys()
    )
    return dict(
        result,
        first_separations=first,
        hull_checks=independent,
        occupancy_and_faces=_occupancy_and_faces(
            prior, events['intervals'], unresolved_order
        ),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, check())
