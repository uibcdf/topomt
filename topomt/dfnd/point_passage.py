"""Finite passage between probe centers under optional virtual graph cuts."""

from copy import deepcopy

from topomt._ackredit import attributed

from ._component_graph import _distances
from .identity import _digest
from .probe_access import _sample
from .volume_balance import _passage_support


def _endpoint(topo, position, backend, checked):
    sample, coordinates, hull = _sample(
        topo, position, backend, from_capture=True, checked=checked
    )
    return dict(sample, position_nm=coordinates, hull=hull)


def _crossings(index, cid, patches, seams, incident):
    """Block each original transition before grouping parallel neighbors."""
    original, available, removed = [], [], []
    seen_patches, seen_seams = set(), set()
    for records in index.values():
        for item in records:
            if item['component_id'] != cid or item['opening_id'] is not None:
                continue
            pids, sid = item['patch_ids'], item['seam_id']
            seen_patches.update(pids)
            if sid is not None:
                seen_seams.add(sid)
            step = dict(region_ids=item['region_ids'], patch_ids=pids, seam_id=sid)
            original.append(step)
            if sid in seams or not patches.isdisjoint(pids):
                if not incident.isdisjoint(pids):
                    raise ValueError('A blocked crossing touches an endpoint patch')
                removed.append(step)
            else:
                available.append(step)
    if patches - seen_patches or seams - seen_seams:
        raise ValueError(
            'Expected internal patch and seam IDs in the endpoint component'
        )
    return original, available, removed


def _adjacency(regions, steps):
    # Keep one reproducible witness per surviving neighbor pair. A second
    # parallel crossing must remain usable when the first one is removed.
    neighbors: dict[int, dict[int, dict]] = {rid: {} for rid in regions}
    for step in steps:
        a, b = step['region_ids']
        neighbors[a].setdefault(b, step)
        neighbors[b].setdefault(a, step)
    return neighbors


def _path(neighbors, distance, ends):
    """Trace one shortest crossing sequence from any incident start region."""
    candidates = distance.keys() & ends
    if not candidates:
        return None
    current = min(candidates, key=lambda rid: (distance[rid], rid))
    ids, steps = [current], []
    while distance[current]:
        previous = min(
            rid for rid in neighbors[current] if distance[rid] == distance[current] - 1
        )
        steps.append(neighbors[current][previous])
        ids.append(previous)
        current = previous
    return dict(region_ids=ids[::-1], crossings=steps[::-1])


def _reach(graph, reached, openings):
    """Keep the actual reachable hull patches of each original opening."""
    by_opening = {}
    for oid, opening in openings.items():
        patches = [
            pid
            for pid in opening['patch_ids']
            if graph['patches'][pid]['region_ids'][0] in reached
        ]
        if patches:
            by_opening[oid] = patches
    return dict(
        region_ids=sorted(reached),
        opening_ids=sorted(by_opening),
        patches_by_opening=by_opening,
    )


def _trial(graph, index, start, end, patches, seams):
    cid = start['component_id']
    if cid is None or end['component_id'] is None or cid != end['component_id']:
        if patches or seams:
            raise ValueError('A virtual cut requires a common finite component')
        status = 'unassigned' if None in (cid, end['component_id']) else 'separate'
        return dict(
            status=status,
            original_route=None,
            route=None,
            from_start=None,
            from_end=None,
            removed_crossings=[],
            restoring_crossings=[],
        )

    incident = set(start['patch_ids']) | set(end['patch_ids'])
    all_steps, remaining, removed = _crossings(index, cid, patches, seams, incident)
    regions = graph['components'][cid - 1]['region_ids']
    seeds, targets = set(start['region_ids']), set(end['region_ids'])
    neighbors = _adjacency(regions, remaining)
    left = _distances(neighbors, seeds)
    route = _path(neighbors, left, targets)
    right = left if route is not None else _distances(neighbors, targets)
    original = route
    if removed:
        # Recover the original order even for equal-length alternatives.
        complete = _adjacency(regions, all_steps)
        original = _path(complete, _distances(complete, seeds), targets)
    if original is None:
        raise ValueError('Original DFND component is disconnected')
    restoring = []
    if route is None:
        for step in removed:
            a, b = step['region_ids']
            if (a in left and b in right) or (b in left and a in right):
                restoring.append(step)
    return dict(
        status='connected' if route is not None else 'cut',
        # Crossings may also occur in the trial route or the removed set.
        # Keep the baseline independent for callers annotating the experiment.
        original_route=deepcopy(original),
        route=route,
        from_start=_reach(graph, left, start['openings']),
        from_end=_reach(graph, right, end['openings']),
        removed_crossings=removed,
        restoring_crossings=deepcopy(restoring),
    )


@attributed('component_analysis')
def _point_passage(topo, start, end, blocked_patch_ids, blocked_seam_ids, backend):
    data = getattr(topo, 'dfnd', None)
    if data is None:
        raise ValueError('A captured DFND shared_faces result is required')
    checked, index = _passage_support(data, topo)
    a = _endpoint(topo, start, backend, checked)
    b = _endpoint(topo, end, backend, checked)
    patches, seams = set(blocked_patch_ids), set(blocked_seam_ids)
    return dict(
        start=a,
        end=b,
        probe_radius=a['probe_radius'],
        structure_index=getattr(data.input_context, 'structure_index', None),
        mesh_key=_digest(
            'mesh', (data.network.substrate_key, data.network.tetra_atoms)
        ),
        result_key=a['result_key'],
        blocked_patch_ids=sorted(patches),
        blocked_seam_ids=sorted(seams),
        source_attribution=data.attribution,
        **_trial(checked[0], index, a, b, patches, seams),
    )
