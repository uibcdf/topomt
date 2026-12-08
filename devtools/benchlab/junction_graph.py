"""Finite region distances, depth cuts and terminal corridor candidates."""

from collections import defaultdict, deque
from fractions import Fraction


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


def _layer_record(adjacency, edges, distance, seeds):
    layers = [
        dict(id=min(g), depth=k, region_ids=g)
        for k, groups in _plateaus(adjacency, distance).items()
        for g in groups
    ]
    owner = {v: row['id'] for row in layers for v in row['region_ids']}
    links = {}
    for (a, b), edge in edges.items():
        pair = tuple(sorted((owner[a], owner[b])))
        if pair[0] != pair[1]:
            link = links.setdefault(
                pair,
                dict(layer_ids=list(pair), region_pairs=[], patch_ids=[], seam_ids=[]),
            )
            link['region_pairs'].append([a, b])
            for field in ('patch_ids', 'seam_ids'):
                link[field].extend(edge[field])
    return dict(
        seeds=sorted(seeds),
        depth={str(i): distance[i] for i in sorted(distance)},
        layers=layers,
        layer_edges=[links[p] for p in sorted(links)],
    )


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


def _cut(adjacency, edges, seeds, positions, center, radius):
    outside = {
        v
        for v, p in positions.items()
        if max(abs(a - b) for a, b in zip(p, center, strict=True)) >= radius
    }
    groups = _partition(adjacency, outside)
    owner = {v: g[0] for g in groups for v in g}
    cut = {
        g[0]: dict(id=g[0], region_ids=g, opening_ids=[], crossings=[]) for g in groups
    }
    split = []
    for opening, vertices in sorted(seeds.items()):
        ids = {owner[v] for v in vertices if v in owner}
        if len(ids) != 1 or not vertices <= outside:
            split.append(opening)
        for group_id in sorted(ids):
            cut[group_id]['opening_ids'].append(opening)
    for a, b in edges:
        if (a in outside) != (b in outside):
            cut[owner[a if a in outside else b]]['crossings'].append([a, b])
    return dict(
        half_width_nm=str(radius),
        groups=list(cut.values()),
        split_or_inner_opening_ids=split,
    )


def _band(inner, outer):
    inner_by_region = {v: g for g in inner['groups'] for v in g['region_ids']}
    inclusion = []
    for g in outer['groups']:
        receiving = {inner_by_region[v]['id'] for v in g['region_ids']}
        (parent,) = receiving
        inclusion.append([g['id'], parent])
    terminals = [g for g in outer['groups'] if g['opening_ids']]
    resolved = not (
        inner['split_or_inner_opening_ids'] or outer['split_or_inner_opening_ids']
    )
    for g in terminals:
        parent = inner_by_region[g['id']]
        resolved &= (
            len(g['opening_ids']) == 1
            and parent['opening_ids'] == g['opening_ids']
            and bool(g['crossings'])
            and bool(parent['crossings'])
        )
    return dict(
        inner=inner,
        outer=outer,
        inclusions=inclusion,
        status='resolved' if resolved else 'unresolved',
        destinations=sorted(g['opening_ids'] for g in terminals),
        terminal_arms=len(terminals) if resolved else None,
    )


def measure_component(
    graph: dict, component_id: int, bands: list[tuple[Fraction, Fraction]]
) -> dict:
    """Measure opening distances and terminal arms from a strict finite graph.

    Parameters
    ----------
    graph, component_id
        A strict DFN graph and one finite component. Each graph node is a
        local free region, including when a tetrahedron has several regions.
    bands
        Inner and outer Cartesian cube half-widths in nm.

    Returns
    -------
    dict
        Per-opening hop fields, connected layers, superlevel depth cuts,
        tied candidate regions and the complete incidence of both band fronts.
        An enclosed component has undefined depth. Unsupported numbers of
        terminals receive no location estimate.

    Raises
    ------
    ValueError
        The finite incidence or requested band widths are inconsistent.
    """
    if any(a <= 0 or b <= a for a, b in bands):
        raise ValueError('Expected increasing, positive cube half-widths')
    comp = next(c for c in graph['components'] if c['id'] == component_id)
    adj, edges, seeds = _incidence(graph, comp)
    nodes = {n['id']: n for n in graph['nodes'] if n['id'] in adj}
    positions = {i: tuple(map(Fraction, n['witness_nm'])) for i, n in nodes.items()}
    fields = {o: _distances(adj, s) for o, s in sorted(seeds.items())}
    depths = (
        {i: min(d[i] for d in fields.values()) for i in sorted(adj)} if fields else {}
    )
    row = dict(
        component_id=component_id,
        opening_ids=sorted(seeds),
        transitions=list(edges.values()),
        per_opening={
            str(o): _layer_record(adj, edges, f, seeds[o]) for o, f in fields.items()
        },
        nearest_depth={str(i): d for i, d in depths.items()} if depths else None,
        depth_tree=_depth_tree(adj, depths) if depths else None,
        optimal_region_ids=[],
        optimum_groups=[],
        center_nm=None,
        bands=[],
    )
    if len(fields) not in (2, 3):
        return row

    def score(i):
        distances = [d[i] for d in fields.values()]
        return (
            sum(distances),
            abs(distances[0] - distances[1]) if len(distances) == 2 else 0,
        )

    best = min(map(score, adj))
    tied = sorted(i for i in adj if score(i) == best)
    center = tuple(
        sum(axis, Fraction()) / len(tied)
        for axis in zip(*(positions[i] for i in tied), strict=True)
    )
    cuts = {
        r: _cut(adj, edges, seeds, positions, center, r)
        for r in sorted({r for band in bands for r in band})
    }
    row.update(
        optimal_region_ids=tied,
        optimum_groups=_partition(adj, tied),
        center_nm=list(map(str, center)),
        bands=[_band(cuts[a], cuts[b]) for a, b in bands],
    )
    return row
