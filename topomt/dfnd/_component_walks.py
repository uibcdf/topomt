"""Sample finite paths using the original interior and absorbing crossings."""

from collections import Counter
from random import Random

from ._component_graph import _distances


def sample(
    neighbors,
    boundary,
    *,
    entry,
    start,
    target,
    direction,
    prune,
    n_walkers,
    seed,
    max_steps,
    keep_paths,
):
    if not boundary:
        raise ValueError('An enclosed component has no absorbing mouth')
    if (
        type(n_walkers) is not int
        or n_walkers < 1
        or type(max_steps) is not int
        or max_steps < 0
    ):
        raise ValueError(
            'n_walkers must be positive and max_steps nonnegative integers'
        )
    if type(seed) is not int:
        raise ValueError('An integer seed is required')
    if type(prune) is not bool or type(keep_paths) is not bool:
        raise ValueError('prune_traps and keep_paths must be booleans')
    if (entry is None) == (start is None):
        raise ValueError('Specify exactly one entry_mouth or start_region')
    if entry is not None and (type(entry) is not int or entry not in boundary):
        raise ValueError('Unknown entry mouth')
    if start is not None and (type(start) is not int or start not in neighbors):
        raise ValueError('Unknown starting region')
    exits = set(boundary)
    depths = {}
    if direction != 'ordinary':
        if type(target) is not int or target not in boundary:
            raise ValueError('Unknown reference mouth')
        depths = _distances(neighbors, boundary[target])
        if direction == 'uphill':
            exits.discard(target)
        elif direction == 'downhill':
            exits = {target}
        else:
            raise ValueError('direction must be uphill or downhill')
    if not exits or (prune and direction != 'uphill'):
        raise ValueError(
            'The walk needs an eligible exit and pruning applies only uphill'
        )

    possible = {}
    reverse: dict[int, set[int]] = {v: set() for v in neighbors}
    for v, adjacent in neighbors.items():
        steps = []
        for u, count in sorted(adjacent.items()):
            if (direction == 'uphill' and depths[u] < depths[v]) or (
                direction == 'downhill' and depths[u] > depths[v]
            ):
                continue
            steps.extend([('region', u)] * count)
            reverse[u].add(v)
        for mouth in sorted(exits):
            steps.extend([('exit', mouth)] * boundary[mouth].get(v, 0))
        possible[v] = steps
    reachable = set(_distances(reverse, {v for m in exits for v in boundary[m]}))
    if prune:
        possible = {
            v: [(tag, u) for tag, u in steps if tag == 'exit' or u in reachable]
            for v, steps in possible.items()
            if v in reachable
        }
    starts = (
        [start]
        if start is not None
        else [v for v, count in sorted(boundary[entry].items()) for _ in range(count)]
    )
    eligible = [v for v in starts if not prune or v in reachable]
    if not eligible:
        raise ValueError('No starting support survives the requested pruning')
    counts = dict.fromkeys(sorted(exits), 0)
    lengths: dict[int, Counter] = {m: Counter() for m in counts}
    visits = dict.fromkeys(sorted(neighbors), 0)
    walkers_visiting = dict.fromkeys(sorted(neighbors), 0)
    trapped = censored = 0
    paths = []
    rng = Random(seed)
    for _ in range(n_walkers):
        v = rng.choice(eligible)
        seen = set()
        route = [v] if keep_paths else None
        mouth = None
        for hop in range(max_steps + 1):
            visits[v] += 1
            seen.add(v)
            if v not in reachable:
                trapped += 1
                outcome = 'trapped'
                break
            if hop == max_steps:
                censored += 1
                outcome = 'censored'
                break
            tag, dest = rng.choice(possible[v])
            if tag == 'exit':
                mouth = dest
                counts[mouth] += 1
                lengths[mouth][hop] += 1
                outcome = 'exited'
                break
            v = dest
            if route is not None:
                route.append(v)
        for reached in seen:
            walkers_visiting[reached] += 1
        if route is not None:
            paths.append(dict(regions=route, exit=mouth, outcome=outcome))
    return dict(
        direction=direction,
        reference_mouth=target,
        entry_mouth=entry,
        start_region=start,
        n_walkers=n_walkers,
        seed=seed,
        max_steps=max_steps,
        pruned=prune,
        jump_rule='uniform_per_free_crossing',
        start_rule='specified_region'
        if start is not None
        else 'uniform_per_eligible_entry_patch',
        excluded_start_patches=len(starts) - len(eligible),
        distances=depths,
        unreachable_region_ids=sorted(neighbors.keys() - reachable),
        exit_counts=counts,
        exit_lengths_hops={m: dict(sorted(h.items())) for m, h in lengths.items()},
        visits=visits,
        walkers_visiting=walkers_visiting,
        trapped=trapped,
        censored=censored,
        paths=paths if keep_paths else None,
    )
