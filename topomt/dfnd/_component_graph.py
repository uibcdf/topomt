"""Connectivity, depth plateaus and cumulative cuts of one strict wet component."""

from collections import defaultdict, deque
from itertools import chain


def _partition(adjacency, members):
    remaining = set(members)
    groups = []
    while remaining:
        start = min(remaining)
        remaining.remove(start)
        group, stack = [start], [start]
        while stack:
            neighbors = remaining.intersection(adjacency[stack.pop()])
            remaining.difference_update(neighbors)
            stack.extend(neighbors)
            group.extend(neighbors)
        groups.append(sorted(group))
    return groups


def _incidence(graph: dict, component: dict) -> tuple[dict, dict, dict]:
    members = set(component['region_ids'])
    adjacency: dict[int, set[int]] = {i: set() for i in members}
    edges: dict[tuple, dict] = {}
    for kind, records in (
        ('patch_ids', graph['patches']),
        ('seam_ids', graph['seams']),
    ):
        for record in records:
            ids = record['region_ids']
            if len(ids) != 2 or not members.intersection(ids):
                continue
            a, b = sorted(ids)
            if a not in members or b not in members:
                raise ValueError('A finite transition crosses component ownership')
            if a == b:
                continue
            adjacency[a].add(b)
            adjacency[b].add(a)
            edge = edges.setdefault(
                (a, b), dict(region_ids=[a, b], patch_ids=[], seam_ids=[])
            )
            edge[kind].append(record['id'])
            if kind == 'seam_ids':
                edge['patch_ids'].extend(record['patch_ids'])
    for e in edges.values():
        for kind in ('patch_ids', 'seam_ids'):
            e[kind] = sorted(set(e[kind]))
    patches = {p['id']: p for p in graph['patches']}
    seeds = {}
    for o in graph['openings']:
        if o['component_id'] != component['id']:
            continue
        hull = [patches[i] for i in o['patch_ids']]
        support = {v for p in hull for v in p['region_ids']}
        if not support or not support <= members or not all(p['on_hull'] for p in hull):
            raise ValueError('An opening has inconsistent hull support')
        seeds[o['id']] = support
    if (
        set(seeds) != set(component['opening_ids'])
        or len(_partition(adjacency, members)) != 1
    ):
        raise ValueError('Invalid finite component or boundary incidence')
    return adjacency, {e: edges[e] for e in sorted(edges)}, seeds


def _distances(adjacency, seeds):
    distance = dict.fromkeys(seeds, 0)
    queue = deque(seeds)
    while queue:
        i = queue.popleft()
        for j in adjacency[i]:
            if j not in distance:
                distance[j] = distance[i] + 1
                queue.append(j)
    return distance


def _plateaus(adjacency, distance):
    levels = defaultdict(list)
    for i, depth in distance.items():
        levels[depth].append(i)
    return {k: _partition(adjacency, levels[k]) for k in sorted(levels)}


def _depth_tree(adjacency, depth):
    higher = []
    levels = []
    plateaus = _plateaus(adjacency, depth)
    for k in sorted(plateaus, reverse=True):
        current = []
        for group in _partition(adjacency, (i for i, v in depth.items() if v >= k)):
            members = set(group)
            current.append(
                dict(
                    id=group[0],
                    region_ids=group,
                    plateaus=[g for g in plateaus[k] if g[0] in members],
                    higher_group_ids=[g['id'] for g in higher if g['id'] in members],
                )
            )
        levels.append(dict(depth=k, groups=current))
        higher = current
    return levels


def bottom_up(adjacency: dict[int, set[int]], mouth_regions: set[int]) -> dict:
    """Raise a cut from below the deepest wet region to the nearest-mouth layer.

    Parameters
    ----------
    adjacency
        One nonempty, connected undirected component. Edges are interior
        face-patch or seam crossings. Node IDs identify the original regions.
    mouth_regions
        All incident regions of all resolved hull openings of the component.
        These have depth zero. An empty set denotes an enclosed component.

    Returns
    -------
    dict
        Integer hop depths, superlevel components and a count-preserving
        column order for the depth plot. Each plateau retains crossings to
        higher components. The minimum region ID names a birth plateau;
        all its equally deep regions remain in the record. Group IDs are
        local to a level. Ocean depths and the tree are undefined if enclosed.

    Raises
    ------
    ValueError
        The input is not a single undirected component with valid mouth seeds.
    """
    if (
        not adjacency
        or not mouth_regions <= adjacency.keys()
        or any(
            v == u or v not in adjacency.get(u, ())
            for v, neighbors in adjacency.items()
            for u in neighbors
        )
    ):
        raise ValueError('Expected an undirected wet component and valid mouth regions')
    depths = _distances(adjacency, mouth_regions or {min(adjacency)})
    if depths.keys() != adjacency.keys():
        raise ValueError('The input contains disconnected wet regions')
    if not mouth_regions:
        return dict(status='enclosed', depths=None, levels=None, region_order=None)

    levels = [dict(depth=max(depths.values()) + 1, groups=[])]
    previous: dict[int, dict] = {}
    columns: dict[int, list[int]] = {}
    for cut in _depth_tree(adjacency, depths):
        owner = {v: i for i, g in previous.items() for v in g['region_ids']}
        current, new_columns = {}, {}
        for source in cut['groups']:
            gid = source['id']
            children = sorted(
                source['higher_group_ids'], key=lambda i: previous[i]['peaks'][0]
            )
            peaks = sorted(p for i in children for p in previous[i]['peaks']) or [gid]
            event = (
                'birth' if not children else 'grow' if len(children) == 1 else 'merge'
            )
            additions: dict[int, list[int]] = defaultdict(list)
            plateaus = []
            for plateau in source['plateaus']:
                contacts: dict[int, list[list[int]]] = defaultdict(list)
                for v in plateau:
                    for u in sorted(adjacency[v]):
                        if u in owner:
                            contacts[owner[u]].append([v, u])
                plateaus.append(dict(region_ids=plateau, contacts=dict(contacts)))
                if children:
                    # Keep each new plateau beside an incident child. A tied
                    # pass can touch several children; contacts retain all of them.
                    first = next(i for i in children if i in contacts)
                    additions[first].extend(plateau)
            new_columns[gid] = (
                list(chain.from_iterable(columns[i] + additions[i] for i in children))
                if children
                else list(source['region_ids'])
            )
            current[gid] = dict(
                id=gid,
                event=event,
                peaks=peaks,
                higher_group_ids=children,
                region_ids=source['region_ids'],
                plateaus=plateaus,
            )
        levels.append(dict(depth=cut['depth'], groups=list(current.values())))
        previous, columns = current, new_columns
    (order,) = columns.values()
    return dict(status='resolved', depths=depths, levels=levels, region_order=order)


def _simple_transit(
    adjacency: dict[int, set[int]], mouths: dict[int, set[int]]
) -> set[int]:
    """Return regions on at least one simple path between the two absorbing mouths."""
    import networkx as nx

    if len(mouths) != 2 or any(
        not s or not s <= adjacency.keys() for s in mouths.values()
    ):
        raise ValueError('Simple transit needs two supported mouths')
    graph = nx.Graph(adjacency)
    terminals = ('inlet', 'outlet')
    for marker, support in zip(terminals, mouths.values(), strict=True):
        graph.add_edges_from((marker, v) for v in support)
    # Closing any simple inlet–outlet path makes a cycle through this edge.
    graph.add_edge(*terminals)
    block = next(b for b in nx.biconnected_components(graph) if set(terminals) <= b)
    return set(adjacency).intersection(block)
