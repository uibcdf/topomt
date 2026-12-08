"""Find connected bands of pairwise shortest-path excess on small tunnel graphs."""

from itertools import combinations

from devtools.benchlab.junction_graph import _distances, _partition


def detour_bands(
    adj: dict,
    seeds: dict,
    *,
    original: dict | None = None,
    original_mouths: dict | None = None,
) -> dict:
    """Test increasingly broad low-detour bands for three-way separation.

    Added terminal chains may affect distances. Every candidate and every
    removal test uses the original finite regions and original mouth supports.
    """
    core = adj if original is None else original
    protected = seeds if original_mouths is None else original_mouths
    distance = {a: _distances(adj, nodes) for a, nodes in seeds.items()}
    excess = {}
    for a, b in combinations(sorted(seeds), 2):
        separation = min(distance[a][v] for v in seeds[b])
        excess[f'{a},{b}'] = {
            v: distance[a][v] + distance[b][v] - separation for v in core
        }
    if not excess:
        raise ValueError('A tunnel profile requires at least two mouths')
    h = {v: max(row[v] for row in excess.values()) for v in core}
    minimum = min(h.values())
    result = dict(
        pair_excess=excess,
        worst_detour=h,
        minimum_detour=minimum,
        minimum_regions=sorted(v for v in core if h[v] == minimum),
        first_threshold=None,
        separators=[],
        tested_thresholds=[],
    )
    if len(seeds) != 3:
        return dict(
            **result,
            status='two_terminals' if len(seeds) == 2 else 'requires_three_mouths',
        )
    terminals = set().union(*protected.values())
    for level in sorted(set(h.values())):
        sets = _partition(core, (v for v in core if h[v] <= level))
        candidates = []
        for members in sets:
            if not terminals.isdisjoint(members):
                continue
            residual = _partition(core, set(core).difference(members))
            owners = {
                a: next((i for i, g in enumerate(residual) if s.issubset(g)), None)
                for a, s in protected.items()
            }
            if None in owners.values() or len(set(owners.values())) != len(seeds):
                continue
            induced = {v: core[v].intersection(members) for v in members}
            diameter = max(max(_distances(induced, [v]).values()) for v in members)
            candidates.append(
                dict(
                    regions=members,
                    diameter_hops=diameter,
                    residual=residual,
                    mouth_to_residual=owners,
                )
            )
        result['tested_thresholds'].append(
            dict(hops=level, connected_sets=len(sets), separators=len(candidates))
        )
        if candidates and result['first_threshold'] is None:
            result.update(first_threshold=level, separators=candidates)
    return dict(**result, status='separated' if result['separators'] else 'unresolved')
