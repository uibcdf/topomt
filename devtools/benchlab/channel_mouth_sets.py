"""Resolve directed exit choices on individual regions of one finite channel."""

from devtools.benchlab.junction_graph import _distances, _plateaus


def directed_mouth_sets(
    adjacency: dict[int, set[int]], mouths: dict[int, set[int]], entry: int
) -> tuple[dict[int, frozenset[int]], dict[int, set[frozenset[int]]]]:
    """Return reachable remote mouths and the immediate nonempty reductions.

    Each mouth is a set of incident regions in one undirected component.
    A walker may stay at the same entry depth or increase it. Crossing an
    absorbing mouth ends the walk. Parallel patches have the same effect on
    reachability and may have different effects on passage probabilities.

    Returns
    -------
    tuple
        For each region, the first mapping gives all reachable remote mouths.
        An empty set indicates that a walker there cannot reach an exit under
        this rule. The second gives the distinct, smaller nonempty sets that
        can be chosen in one crossing, including direct absorption. A shared
        plateau can distribute these crossings among several of its members.
    """
    if entry not in mouths or any(
        not support or not support.issubset(adjacency) for support in mouths.values()
    ):
        raise ValueError(
            'Each mouth needs support in the graph and the entry must be a mouth'
        )
    depth = _distances(adjacency, mouths[entry])
    if depth.keys() != adjacency.keys():
        raise ValueError('The directed mouth study needs one connected component')

    outlets: dict[int, set[int]] = {v: set() for v in adjacency}
    for mouth, support in mouths.items():
        if mouth != entry:
            for v in support:
                outlets[v].add(mouth)

    labels: dict[int, frozenset[int]] = {}
    layers = _plateaus(adjacency, depth)
    for level in sorted(layers, reverse=True):
        for group in layers[level]:
            destinations: set[int] = set()
            for v in group:
                destinations.update(outlets[v])
                for u in adjacency[v]:
                    if depth[u] > level:
                        destinations.update(labels[u])
            # Every member of this plateau can reach every other member.
            labels.update(dict.fromkeys(group, frozenset(destinations)))

    choices = {}
    for v, neighbors in adjacency.items():
        steps = {labels[u] for u in neighbors if depth[u] > depth[v]}
        steps.update(frozenset({mouth}) for mouth in outlets[v])
        choices[v] = {dest for dest in steps if dest and dest < labels[v]}
    return labels, choices
