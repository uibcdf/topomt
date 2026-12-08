"""First passage on a finite tunnel graph oriented away from one mouth."""

from collections import Counter, defaultdict
from fractions import Fraction
from heapq import heapify, heappop, heappush
from random import Random

from devtools.benchlab.junction_graph import _distances


def outward_walk(
    edges: list[tuple[int, int]],
    exits: list[tuple[int, int]],
    source: int,
    *,
    first_touch: bool = False,
) -> dict:
    """Measure mass carried by every strictly ascending route, including dead ends.

    Repeated edges and hull patches contribute separate votes. An arrival at
    a destination support can continue inwards under the crossing rule. With
    first_touch it terminates there. All masses refer to the injected ensemble.
    """
    links: dict[int, Counter] = defaultdict(Counter)
    for a, b in edges:
        links[a][b] += 1
        links[b][a] += 1
    patches: dict[int, Counter] = defaultdict(Counter)
    for v, mouth in exits:
        patches[mouth][v] += 1
        links.setdefault(v, Counter())
    if source not in patches or len(patches) < 2:
        raise ValueError('The entry and at least one destination mouth are required')
    depth = _distances(links, patches[source])
    if depth.keys() != links.keys():
        raise ValueError('The input must be one finite connected channel')
    order = sorted(links, key=lambda v: (depth[v], v))
    targets = sorted(patches.keys() - {source})
    zero = Fraction(0)
    # Hull absorption uses its own action even when a region touches more than one mouth.
    jumps, exit_at = {}, {}
    q: dict[int, dict[int, Fraction]] = {}
    for v in reversed(order):
        local = {m: patches[m][v] for m in targets if v in patches[m]}
        onward = {u: n for u, n in links[v].items() if depth[u] > depth[v]}
        if first_touch and local:
            onward.clear()
        votes = sum(local.values()) + sum(onward.values())
        jumps[v] = {u: Fraction(n, votes) for u, n in sorted(onward.items())}
        exit_at[v] = {m: Fraction(n, votes) for m, n in local.items()}
        q[v] = {
            m: exit_at[v].get(m, zero)
            + sum((p * q[u][m] for u, p in jumps[v].items()), zero)
            for m in targets
        }

    arrivals = dict.fromkeys(order, zero)
    source_count = sum(patches[source].values())
    for v, count in patches[source].items():
        arrivals[v] = Fraction(count, source_count)
    exited = dict.fromkeys(targets, zero)
    traps, regions, flowing_edges = {}, {}, {}
    for v in order:
        mass = arrivals[v]
        for m, p in exit_at[v].items():
            exited[m] += mass * p
        if mass and not jumps[v] and not exit_at[v]:
            traps[v] = mass
        through = {m: mass * q[v][m] for m in targets}
        regions[v] = dict(
            depth=depth[v],
            visit=mass,
            through=through,
            through_trapped=mass - sum(through.values()),
            destinations=[m for m in targets if through[m]],
        )
        for u, p in jumps[v].items():
            arrivals[u] += mass * p
            if mass:
                flowing_edges[v, u] = {m: mass * p * q[u][m] for m in targets}
    success = sum(exited.values(), zero)
    trapped = sum(traps.values(), zero)
    if success + trapped != 1 or any(
        exited[m]
        != sum(Fraction(n, source_count) * q[v][m] for v, n in patches[source].items())
        for m in targets
    ):
        raise ValueError('Forward and backward exit or trapped masses disagree')

    shared = {v for v in order if len(regions[v]['destinations']) > 1}
    front, boundaries = set(), {}
    for m in targets:
        contacts, flowing = [], []
        for v in sorted(shared):
            for u in sorted(links[v]):
                if regions[u]['destinations'] != [m]:
                    continue
                contacts.append([v, u])
                flux = flowing_edges.get((v, u), {}).get(m, zero)
                if flux:
                    flowing.append({'from': v, 'to': u, 'successful_flux': flux})
                    front.add(v)
        shared_absorption = {
            v: arrivals[v] * exit_at[v][m] for v in sorted(shared) if m in exit_at[v]
        }
        boundaries[m] = dict(
            all_contacts=contacts, flowing=flowing, shared_absorption=shared_absorption
        )
        if len(targets) > 1:
            # A successful route either starts exclusive, crosses this frontier,
            # or absorbs at a shared node. Its reachable destinations can only shrink.
            entered_exclusive = sum(
                Fraction(n, source_count) * q[v][m]
                for v, n in patches[source].items()
                if regions[v]['destinations'] == [m]
            )
            accounted = (
                entered_exclusive
                + sum(shared_absorption.values())
                + sum(edge['successful_flux'] for edge in flowing)
            )
            if accounted != exited[m]:
                raise ValueError('The shared-to-exclusive flux lost successful routes')
    return dict(
        source=source,
        exit_mass=exited,
        trapped_mass=trapped,
        traps=traps,
        exit_given_success={
            m: exited[m] / success if success else None for m in targets
        },
        regions=regions,
        boundaries=boundaries,
        shared_front=sorted(front),
    )


def route_costs(neighbors: dict, depth: dict, destinations: set) -> tuple[dict, dict]:
    """Minimize decreasing, then level steps, then hops to a destination support."""
    costs = {t: (0, 0, 0) for t in destinations}
    next_node = {}
    queue = [(cost, t) for t, cost in costs.items()]
    heapify(queue)
    while queue:
        cost, v = heappop(queue)
        if cost != costs[v]:
            continue
        for u in sorted(neighbors[v]):
            new = (
                cost[0] + (depth[v] < depth[u]),
                cost[1] + (depth[v] == depth[u]),
                cost[2] + 1,
            )
            if u not in costs or new < costs[u]:
                costs[u] = new
                next_node[u] = v
                heappush(queue, (new, u))
    return costs, next_node


def sample_paths(
    edges: list[tuple[int, int]],
    exits: list[tuple[int, int]],
    source: int,
    *,
    count: int,
    seed: int,
) -> dict:
    """Run actual equal-crossing trajectories with a fixed independent random stream."""
    neighbors: dict[int, list[int]] = defaultdict(list)
    for a, b in edges:
        neighbors[a].append(b)
        neighbors[b].append(a)
    for v, _ in exits:
        neighbors.setdefault(v, [])
    starts = sorted(v for v, m in exits if m == source)
    if not starts or not any(m != source for _, m in exits) or count < 0:
        raise ValueError('Sampling requires two mouths and a nonnegative batch size')
    depth = _distances(neighbors, starts)
    choices: dict[int, list[tuple[int | None, int | None]]] = {
        v: [(u, None) for u in sorted(adj) if depth[u] > depth[v]]
        for v, adj in neighbors.items()
    }
    for v, m in sorted(exits):
        if m != source:
            choices[v].append((None, m))
    rng = Random(seed)
    routes: Counter[tuple[tuple[int, ...], int]] = Counter()
    traps: Counter[int] = Counter()
    exited = dict.fromkeys(sorted({m for _, m in exits if m != source}), 0)
    for _ in range(count):
        v = starts[rng.randrange(len(starts))]
        path = [v]
        while choices[v]:
            next_region, exit_mouth = choices[v][rng.randrange(len(choices[v]))]
            if next_region is None:
                assert exit_mouth is not None
                routes[tuple(path), exit_mouth] += 1
                exited[exit_mouth] += 1
                break
            v = next_region
            path.append(v)
        else:
            traps[v] += 1
    return dict(
        injected=count,
        seed=seed,
        exited=exited,
        trapped=sum(traps.values()),
        trap_counts=dict(sorted(traps.items())),
        successful_routes=[
            dict(regions=list(path), mouth=m, count=n)
            for (path, m), n in sorted(routes.items())
        ],
    )
