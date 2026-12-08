"""Measure connected junction supports and the corridors left by their removal."""

from itertools import combinations

from devtools.benchlab.junction_graph import _distances, _partition


def _cut(graph: dict, mouths: dict, members: set, seeds: set) -> dict:
    zones = sorted(
        _partition(graph, members),
        key=lambda z: min(seeds.intersection(z), default=max(graph) + 1),
    )
    owner = {v: i for i, z in enumerate(zones) for v in z}
    arms: list[list[int]] = [[] for z in zones]
    bridges = []
    pieces = []
    valid = bool(zones) and all(seeds.intersection(z) for z in zones)
    for group in _partition(graph, graph.keys() - members):
        nodes = set(group)
        touched = sorted(m for m, s in mouths.items() if s & nodes)
        incident = sorted({owner[u] for v in group for u in graph[v] if u in owner})
        if touched:
            if len(touched) == 1 and len(incident) == 1 and mouths[touched[0]] <= nodes:
                arms[incident[0]].append(touched[0])
            else:
                valid = False
        elif len(incident) == 2:
            bridges.append(incident)
        elif len(incident) != 1:
            valid = False
        pieces.append(dict(regions=group, mouths=touched, zones=incident))
    degrees = [
        len(ends) + sum(i in link for link in bridges) for i, ends in enumerate(arms)
    ]
    valid = (
        valid
        and sum(map(len, arms)) == len(mouths)
        and all(d >= 3 for d in degrees)
        and len(bridges) == len(zones) - 1
    )
    return dict(
        valid=valid,
        zones=zones,
        seed_groups=[sorted(seeds.intersection(z)) for z in zones],
        terminal_arms=[sorted(x) for x in arms],
        internal_corridors=sorted(bridges),
        degrees=degrees,
        residual=pieces,
    )


def _thin(graph, mouths, initial, seeds, reverse_ties):
    band = set().union(*initial['zones'])
    distance = _distances(graph, seeds)
    order = sorted(
        band - seeds, key=lambda v: (-distance[v], -v if reverse_ties else v)
    )
    fields = ('seed_groups', 'terminal_arms', 'internal_corridors')
    result = initial
    while True:
        removed = False
        for v in order:
            if v in band:
                trial = _cut(graph, mouths, band - {v}, seeds)
                if trial['valid'] and all(trial[k] == initial[k] for k in fields):
                    band.remove(v)
                    result = trial
                    removed = True
        if not removed:
            return result


def extent(graph: dict, mouths: dict) -> dict:
    """Compare all terminal triples before evaluating coordinates or named landmarks."""
    if len(mouths) < 3:
        raise ValueError('At least three terminal supports are required')
    distances = {m: _distances(graph, s) for m, s in mouths.items()}
    excess = {}
    for a, b in combinations(sorted(mouths), 2):
        separation = min(distances[a][v] for v in mouths[b])
        excess[a, b] = {
            v: distances[a][v] + distances[b][v] - separation for v in graph
        }
    offsets = {v: float('inf') for v in graph}
    triples = []
    for triple in combinations(sorted(mouths), 3):
        pairs = list(combinations(triple, 2))
        worst = {v: max(excess[p][v] for p in pairs) for v in graph}
        minimum = min(worst.values())
        triples.append(
            dict(
                mouths=list(triple),
                minimum=minimum,
                regions=sorted(v for v, h in worst.items() if h == minimum),
            )
        )
        for v, h in worst.items():
            offsets[v] = min(offsets[v], h - minimum)
    seeds = {v for v, h in offsets.items() if h == 0}
    terminal = set.union(*mouths.values())
    first_width = None
    first = None
    widths = []
    for w in range(1 + int(min(offsets[v] for v in terminal))):
        members = {v for v, h in offsets.items() if h <= w}
        cut = _cut(graph, mouths, members, seeds)
        widths.append(
            dict(extra_hops=w, terminal_contact=sorted(terminal & members), **cut)
        )
        if first is None and cut['valid']:
            first_width, first = w, cut
    thinned = (
        {}
        if first is None
        else {
            name: _thin(graph, mouths, first, seeds, descending)
            for name, descending in [
                ('ascending_ties', False),
                ('descending_ties', True),
            ]
        }
    )
    return dict(
        triples=triples,
        cores=_partition(graph, seeds),
        widths=widths,
        first_width=first_width,
        initial=first,
        thinned=thinned,
    )
