"""Distances and first-exit probabilities on a captured strict tunnel graph."""

from collections import Counter, deque

import numpy as np
from scipy.sparse import coo_matrix  # type: ignore[import-untyped]
from scipy.sparse.linalg import splu  # type: ignore[import-untyped]

from topomt._ackredit import attributed, scientific_call


def _crossing_kernel(graph: dict, component: dict) -> tuple[dict, dict]:
    """Count each original finite crossing and absorbing boundary patch once."""
    ids = sorted(component['region_ids'])
    pos = {v: i for i, v in enumerate(ids)}
    neighbors: dict[int, Counter] = {v: Counter() for v in ids}
    mouths = {
        o['id']: o['patch_ids']
        for o in graph['openings']
        if o['component_id'] == component['id']
    }
    if set(mouths) != set(component['opening_ids']):
        raise ValueError('A tunnel requires the complete set of absorbing mouths')
    boundary: dict[int, Counter[int]] = {m: Counter() for m in mouths}
    mouth_at = {p: m for m, patches in mouths.items() for p in patches}
    if len(mouth_at) != sum(map(len, mouths.values())):
        raise ValueError('A hull crossing belongs to multiple mouths')
    seen = set()
    for record in graph['patches']:
        vertices = record['region_ids']
        if not any(v in pos for v in vertices):
            continue
        if not all(v in pos for v in vertices):
            raise ValueError('A crossing spans distinct finite components')
        if record['on_hull'] and len(vertices) == 1 and record['id'] in mouth_at:
            boundary[mouth_at[record['id']]][vertices[0]] += 1
            seen.add(record['id'])
        elif not record['on_hull'] and len(vertices) == 2:
            left, right = vertices
            neighbors[left][right] += 1
            neighbors[right][left] += 1
        elif not (
            not record['on_hull'] and len(vertices) == 1 and record.get('seam_ids')
        ):
            raise ValueError('Unresolved passage in the strict component')
    if seen != set(mouth_at):
        raise ValueError('Incomplete absorbing mouth support')
    for seam in graph['seams']:
        a, b = seam['region_ids']
        if a not in pos and b not in pos:
            continue
        if a not in pos or b not in pos:
            raise ValueError('A seam spans distinct finite components')
        neighbors[a][b] += 1
        neighbors[b][a] += 1

    return neighbors, boundary


def _opening_fields(
    graph: dict, component: dict
) -> dict[int, dict[int, tuple[int, float]]]:
    neighbors, boundary = _crossing_kernel(graph, component)
    return _solve_openings(neighbors, boundary)


def _solve_openings(
    neighbors: dict, boundary: dict
) -> dict[int, dict[int, tuple[int, float]]]:
    if not boundary:
        raise ValueError('An enclosed component has no absorbing mouth')
    ids = sorted(neighbors)
    pos = {v: i for i, v in enumerate(ids)}
    # Solve the Dirichlet problem once per mouth with the same sparse factorization.
    degree = np.array([sum(neighbors[v].values()) for v in ids], dtype=float)
    for locations in boundary.values():
        for v, count in locations.items():
            degree[pos[v]] += count
    rows, cols, values = list(range(len(ids))), list(range(len(ids))), degree.tolist()
    for v, links in neighbors.items():
        for u, count in links.items():
            rows.append(pos[v])
            cols.append(pos[u])
            values.append(-count)
    matrix = coo_matrix((values, (rows, cols)), shape=(len(ids), len(ids))).tocsc()
    solver = scientific_call('scipy', splu, matrix)
    total = np.zeros(len(ids))
    fields = {}
    for m, locations in boundary.items():
        hops = dict.fromkeys(locations, 0)
        queue = deque(hops)
        while queue:
            v = queue.popleft()
            for u in neighbors[v]:
                if u not in hops:
                    hops[u] = hops[v] + 1
                    queue.append(u)
        if len(hops) != len(ids):
            raise ValueError('A region cannot reach the requested mouth')
        rhs = np.zeros(len(ids))
        for v, count in locations.items():
            rhs[pos[v]] = count
        q = solver.solve(rhs)
        if (
            not np.all(np.isfinite(q))
            or np.min(q) < -1e-10
            or np.max(q) > 1 + 1e-10
            or np.max(np.abs(matrix @ q - rhs) / degree) > 1e-10
        ):
            raise ArithmeticError('Unresolved first-exit probabilities')
        q = np.clip(q, 0, 1)
        total += q
        fields[m] = {v: (hops[v], float(q[pos[v]])) for v in ids}
    if np.max(np.abs(total - 1)) > 1e-10:
        raise ArithmeticError('First-exit probabilities do not sum to one')
    return fields


@attributed('dfnd')
def _channel_profile(data, feature, children):
    graph = data.dfn.region_graph
    key = getattr(feature, 'component_key', None)
    if not graph or not key:
        raise ValueError(
            'Channel mouth profiles require DFND shared_faces connectivity'
        )
    candidates = [c for c in graph['components'] if c.get('component_key') == key]
    if len(candidates) != 1:
        raise ValueError('Channel has no matching strict component in this query')
    comp = candidates[0]
    openings = {
        o['external_link_key']: o['id']
        for o in graph['openings']
        if o['component_id'] == comp['id']
    }
    mouth_ids = {}
    for child in children:
        if child.feature_type == 'mouth':
            link = getattr(child, 'external_link_key', None)
            if (
                getattr(child, 'parent_component_key', None) != key
                or link not in openings
            ):
                raise ValueError('Registered mouth does not match this strict channel')
            mouth_ids[child.feature_id] = openings[link]
    if (
        len(openings) < 2
        or len(mouth_ids) != len(openings)
        or set(mouth_ids.values()) != set(openings.values())
    ):
        raise ValueError('Channel requires one registered mouth per strict opening')
    fields = _opening_fields(graph, comp)
    ordered = dict(sorted(mouth_ids.items(), key=lambda item: item[1]))
    records = {}
    for v in sorted(comp['region_ids']):
        node = graph['nodes'][v]
        records[v] = dict(
            tetrahedron_id=node['tetrahedron_id'],
            witness_nm=list(node['witness_nm']),
            mouths={
                m: dict(
                    distance_hops=fields[oid][v][0],
                    first_exit_probability=fields[oid][v][1],
                )
                for m, oid in ordered.items()
            },
        )
    return dict(
        feature_id=feature.feature_id,
        component_id=comp['id'],
        component_key=key,
        result_key=data.dfn.parameters['result_key'],
        probe_radius_nm=data.dfn.query.probe_radius,
        jump_rule='uniform_per_free_crossing',
        distance_unit='interior_crossings',
        mouths=ordered,
        regions=records,
    )
