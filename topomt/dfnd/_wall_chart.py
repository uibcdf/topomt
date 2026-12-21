"""Exact height events on a positive coplanar spherical wall chart."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise

from topomt._ackredit import scientific_call

from ._component_graph import _partition, _simple_transit
from .core._homogeneous import planar_skeletons
from .core.mesh_seams import _area
from .core.probe_regions import Partition, ProbeAtlas, _cap, along, cross, dot, sub

VERTICAL = (0, 0, 1)
Point = tuple[F, ...]
Edge = tuple[Point, Point]


def _wall_chart(atoms, probe, bounds):
    """Clip the exact floor power cells to a rectangular footprint."""
    floor = dict(sorted(atoms.items()))
    atlas = ProbeAtlas(
        [p for p, _ in floor.values()], [r for _, r in floor.values()], probe
    )
    if len(atlas.sites) != len(floor):
        raise ValueError('Duplicate wall centers')
    lo, hi = bounds
    corners = tuple(
        (x * atlas.scale, y * atlas.scale, F(0))
        for x, y in ((lo[0], lo[1]), (hi[0], lo[1]), (hi[0], hi[1]), (lo[0], hi[1]))
    )
    planes = [
        [atlas.bisector(i, j) for j in atlas.sites if j != i] for i in atlas.sites
    ]
    edges: dict[Edge, set[int]] = defaultdict(set)
    vertices: set[Point] = set()
    covered = F(0)
    for i, (points, sides) in enumerate(planar_skeletons(corners, planes)):
        face = _cap(points, VERTICAL)
        area = _area(face, (0, 1))
        if not area:
            continue
        covered += area
        vertices.update(points)
        for edge in sides:
            edges[edge].add(i)
    if covered != _area(corners, (0, 1)):
        raise ArithmeticError('The clipped power cells do not cover the footprint')
    # Split both copies of shared collinear edges at every incident vertex.
    common: dict[Edge, set[int]] = defaultdict(set)
    for (a, b), owners in edges.items():
        points = sorted(
            p for p in vertices if a <= p <= b and not any(cross(sub(p, a), sub(b, a)))
        )
        for edge in pairwise(points):
            common[edge].update(owners)
    scale2 = atlas.scale**2
    heights = {
        p: F(-min(atlas.power(p, i) for i in atlas.sites), scale2)
        for p in sorted(vertices)
    }
    if min(heights.values()) <= 0:
        raise ValueError('The floor must define positive height throughout the chart')
    atom_ids = list(floor)
    saddles = {}
    for edge, owners in sorted(common.items()):
        owner = min(owners)
        a, b = edge
        vector = sub(b, a)
        parameter = F(dot(sub(atlas.xyz[owner], a), vector), dot(vector, vector))
        peak = along(a, b, max(F(0), min(F(1), parameter)))
        height = F(-atlas.power(peak, owner), scale2)
        if height < max(heights[p] for p in edge) or height != F(
            -min(atlas.power(peak, i) for i in atlas.sites), scale2
        ):
            raise ArithmeticError('An edge peak is outside its stated wall carrier')
        saddles[edge] = height, peak, [atom_ids[i] for i in sorted(owners)]
    return atlas, heights, saddles


def _births(heights, saddles):
    """Record plateaus that have no incident lower-height component."""
    by_level = defaultdict(set)
    immediate = {p: set() for p in heights}
    for p, height in heights.items():
        by_level[height].add(p)
    for (a, b), (threshold, _, _) in saddles.items():
        for p, q in ((a, b), (b, a)):
            if heights[p] == threshold:
                immediate[p].add(q)
    return [
        (level, group)
        for level, tied in sorted(by_level.items())
        for group in _partition(immediate, tied)
        if not any(heights[q] < level for p in group for q in immediate[p])
    ]


def _trigger_edges(heights, saddles, selected):
    """Contract older components and retain every simple joining route at the event."""
    by_level = defaultdict(list)
    for edge, (threshold, _, _) in saddles.items():
        by_level[threshold].append(edge)
    links = {p: set() for p in heights}
    start, end = selected
    start_level = max(heights[start], heights[end])
    for level, added in sorted(by_level.items()):
        active = (
            [p for p in heights if heights[p] <= level] if level >= start_level else ()
        )
        before = _partition(links, active)
        for a, b in added:
            links[a].add(b)
            links[b].add(a)
        if not active:
            continue
        after = _partition(links, active)
        if not any(start in group and end in group for group in after):
            continue
        # Give every new crossing a node. This keeps parallel tied crossings
        # distinct when the already connected basins collapse to single nodes.
        event_links: dict[int, set[int]] = defaultdict(set)
        owner = {p: i for i, group in enumerate(before) for p in group}
        crossings = {}
        for edge in added:
            a, b = [owner[p] for p in edge]
            if a == b:
                continue
            i = len(before) + len(crossings)
            crossings[i] = edge
            event_links[i].update((a, b))
            event_links[a].add(i)
            event_links[b].add(i)
        routes = scientific_call(
            'networkx',
            _simple_transit,
            event_links,
            {0: {owner[start]}, 1: {owner[end]}},
        )
        return level, [crossings[i] for i in sorted(routes & crossings.keys())]
    raise ArithmeticError('The two wall basins never meet within the supplied chart')


def _predict_wall_passes(atlas, heights, saddles):
    """Find the first join between the two lowest wall basins."""
    births = _births(heights, saddles)
    if len(births) < 2 or len(births) > 2 and births[1][0] == births[2][0]:
        raise ValueError('The chart does not define two unambiguous lowest basins')
    chosen = sorted(births[:2], key=lambda b: b[1])
    level, edges = _trigger_edges(heights, saddles, [group[0] for _, group in chosen])

    def xy(p):
        return [str(F(v) / atlas.scale) for v in p[:2]]

    def basin(row):
        height, group = row
        return dict(height2_nm2=str(height), vertices_xy_nm=[xy(p) for p in group])

    passes: dict[Point, dict] = {}
    for edge in edges:
        _, p, atoms_on_edge = saddles[edge]
        row = passes.setdefault(
            p, dict(xy_nm=xy(p), limiting_atoms=[], support_edges=[])
        )
        row['limiting_atoms'] = sorted(set(row['limiting_atoms']).union(atoms_on_edge))
        row['support_edges'].append([xy(v) for v in edge])
    return dict(
        selected_basins=list(map(basin, chosen)),
        births=list(map(basin, births)),
        first_join_height2_nm2=str(level),
        passes=[passes[p] for p in sorted(passes)],
        graph_vertices=len(heights),
        graph_edges=len(saddles),
    )


def _closed_ball_groups(atoms, expansion):
    """Use all closed expanded balls as a conservative connectivity superset."""
    groups = Partition(atoms)
    # Skip pairs whose x intervals are disjoint, and keep tangencies.
    sweep = sorted(
        (p[0] - r - expansion, i, p, r + expansion) for i, (p, r) in atoms.items()
    )
    active = []
    for low, i, p, r in sweep:
        active = [row for row in active if row[0] >= low]
        for _, j, q, s in active:
            if groups.root(i) != groups.root(j):
                delta = sub(p, q)
                if dot(delta, delta) <= (r + s) ** 2:
                    groups.join(i, j)
        active.append((p[0] + r, i, p, r))
    return sorted(sorted(group) for group in groups.groups())
