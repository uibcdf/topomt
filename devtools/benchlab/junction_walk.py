"""Branch fronts and competing first exits on a finite BenchLab region graph."""

from collections import defaultdict

import numpy as np

from devtools.benchlab.junction_graph import _distances, _partition, _plateaus


def _root_front(adj, seeds, root):
    """Find the last layer shared by the other two complete openings."""
    distance = _distances(adj, seeds[root])
    other = [s for o, s in seeds.items() if o != root]
    previous = set(adj)
    for level in range(1, max(distance.values()) + 2):
        groups = _partition(adj, (v for v in adj if distance[v] >= level))
        owners = [
            next((i for i, g in enumerate(groups) if s.issubset(g)), None)
            for s in other
        ]
        if None in owners:
            return dict(opening=root, level=None, region_ids=[], status='lost_seed_set')
        if owners[0] != owners[1]:
            support = sorted(v for v in previous if distance[v] == level - 1)
            return dict(
                opening=root, level=level - 1, region_ids=support, status='split'
            )
        previous = set(groups[int(owners[0])])
    raise ValueError('Opening distances exceed their graph')


def _fronts(adj, seeds):
    if len(seeds) != 3:
        return dict(
            status='requires_three_openings', roots=[], band_ids=[], separates=False
        )
    roots = [_root_front(adj, seeds, o) for o in sorted(seeds)]
    band = set().union(*(f['region_ids'] for f in roots))
    residual = _partition(adj, set(adj) - band)
    arms = {
        str(o): next((g for g in residual if s.issubset(g)), [])
        for o, s in seeds.items()
    }
    pieces = _partition(adj, band)
    connected = len(pieces) == 1
    distinct = all(arms.values()) and len({g[0] for g in arms.values()}) == 3
    separates = connected and distinct and all(f['status'] == 'split' for f in roots)
    return dict(
        status='separated' if separates else 'unresolved',
        roots=roots,
        band_ids=sorted(band),
        connected=connected,
        connected_pieces=pieces,
        distinct_terminals_after_removal=distinct,
        separates=separates,
        arms=arms,
    )


def _propagate(p, boundary, q):
    # Successive doubling sums disjoint exit-time intervals. The mass still
    # inside after the last interval bounds every uncounted exit probability.
    surviving = p.copy()
    escaped = boundary.copy()
    steps = 1
    for _ in range(40):
        tail = float(surviving.sum(axis=1).max())
        if tail < 1e-12:
            error = float(np.abs(escaped - q).max())
            if error > 1e-10:
                raise ValueError('Propagation and the harmonic solution disagree')
            return steps, tail, error
        escaped = escaped + surviving @ escaped
        surviving = surviving @ surviving
        steps *= 2
    raise ValueError('Finite-time absorption tail exceeds the budget')


def _walk(ids, openings, w, exits):
    degree = w.sum(axis=1) + exits.sum(axis=1)
    p = w / degree[:, None]
    boundary = exits / degree[:, None]
    operator = np.eye(len(ids)) - p
    q = np.linalg.solve(operator, boundary)
    if (
        not np.all(np.isfinite(q))
        or np.min(q) < -1e-10
        or np.max(q) > 1 + 1e-10
        or np.max(np.abs(q.sum(axis=1) - 1)) > 1e-10
    ):
        raise ValueError('Invalid first-exit probabilities')
    steps, tail, error = _propagate(p, boundary, q)
    entropy = -(q * np.log(np.clip(q, np.finfo(float).tiny, None))).sum(axis=1)
    highest_entropy = float(np.max(entropy))
    best_ids = [
        i for i, h in zip(ids, entropy, strict=True) if highest_entropy - h <= 1e-10
    ]

    # Columns specify entry through one mouth or through all hull patches.
    entry = np.column_stack((exits, exits.sum(axis=1)))
    entry /= entry.sum(axis=0)
    visits = np.linalg.solve(operator.T, entry)
    mean_steps = visits.sum(axis=0)
    fractions = visits / mean_steps
    if np.max(np.abs(fractions[:, -1] - degree / degree.sum())) > 1e-10:
        raise ValueError('Matched entry does not reproduce the jump occupation')
    sources = [*map(str, openings), 'all']
    return dict(
        ids=ids,
        q=q.tolist(),
        entropy_nats=entropy.tolist(),
        entropy_max_ids=best_ids,
        degree=degree.tolist(),
        visits={k: f.tolist() for k, f in zip(sources, fractions.T, strict=True)},
        mean_steps=dict(zip(sources, mean_steps.tolist(), strict=True)),
        propagation_steps=steps,
        surviving_mass=tail,
        propagation_error=error,
    )


def analyze_network(edges: list[tuple[int, int]], exits: list[tuple[int, int]]) -> dict:
    """Compare branching fronts, exit probabilities and visits before and after grouping.

    Parameters
    ----------
    edges
        Undirected region pairs, one per connected interior crossing.
    exits
        Region and opening ID for each absorbing patch. IDs may overlap
        between the region and opening namespaces.

    Returns
    -------
    dict
        Per-region and per-group walks in the listed ID order, terminal fronts
        and errors when lifting one macro probability to every member.

    Raises
    ------
    ValueError
        If the supplied finite component lacks a reachable exit or a numerical
        control fails.
    """
    if not exits or any(a == b for a, b in edges):
        raise ValueError('Expected distinct interior neighbours and an absorbing patch')
    ids = sorted({v for pair in edges for v in pair} | {v for v, _ in exits})
    openings = sorted({o for _, o in exits})
    pos = {v: i for i, v in enumerate(ids)}
    col = {o: j for j, o in enumerate(openings)}
    adj: dict[int, set[int]] = {v: set() for v in ids}
    w = np.zeros((len(ids), len(ids)))
    boundary = np.zeros((len(ids), len(openings)))
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
        w[pos[a], pos[b]] += 1
        w[pos[b], pos[a]] += 1
    if len(_partition(adj, ids)) != 1:
        raise ValueError('Analyze one finite component at a time')
    seeds: dict[int, set[int]] = defaultdict(set)
    for v, o in exits:
        seeds[o].add(v)
        boundary[pos[v], col[o]] += 1

    depth = _distances(adj, set().union(*seeds.values()))
    groups = sorted(g for level in _plateaus(adj, depth).values() for g in level)
    membership = np.zeros((len(ids), len(groups)))
    for j, g in enumerate(groups):
        membership[[pos[v] for v in g], j] = 1
    fine = _walk(ids, openings, w, boundary)
    macro = _walk(
        [g[0] for g in groups],
        openings,
        membership.T @ w @ membership,
        membership.T @ boundary,
    )
    degree = np.asarray(fine['degree'])
    micro_q = np.asarray(fine['q'])
    macro_q = np.asarray(macro['q'])
    averages = (membership.T @ (degree[:, None] * micro_q)) / (membership.T @ degree)[
        :, None
    ]
    transition = np.column_stack((w @ membership, boundary)) / degree[:, None]
    nonlumpable = [
        g
        for g in groups
        if np.any(np.ptp(transition[[pos[v] for v in g]], axis=0) > 1e-12)
    ]
    return dict(
        openings=openings,
        groups=groups,
        fronts=_fronts(adj, seeds),
        fine=fine,
        macro=macro,
        nonlumpable_groups=nonlumpable,
        max_lift_error=float(np.abs(membership @ macro_q - micro_q).max()),
        max_group_mean_error=float(np.abs(macro_q - averages).max()),
    )
