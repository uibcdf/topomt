"""Search a clipped geometric graph for physical winding around a covered axis."""

import argparse
from collections import deque
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from time import process_time

from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab import helical_clipped as clipped
from devtools.benchlab import helical_paths as paths
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.opening_points import _bound
from devtools.reference_validator.model import Model, decode_point
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from topomt._ackredit import attributed

NAME = 'toroidal_void'
CASE = catalog.STUDIES / NAME
PROTOCOL = 'd737dc70ecadbf339b43bc69503cbf5e19aecf9a8610f880ddca782ad0fb98ff'
REFERENCE = 'd43f479f9a4401a0009d2bfde47113d02b62f48627ac12aa27e65442b4efd47e'


def inputs() -> tuple[dict, list[Model]]:
    """Bind both probes to the original PDB and verified complete hull."""
    for name, digest in [
        ('reference_v1.json', REFERENCE),
        ('circuit_protocol.md', PROTOCOL),
    ]:
        if sha256((CASE / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f'Changed {name}')
    receipt = catalog.read_reference(NAME)
    models = [
        catalog_hull_model(catalog.PDBS[NAME], receipt, p) for p in receipt['profiles']
    ]
    low, high = models
    if low.atoms != high.atoms or low.domain != high.domain or low.probe >= high.probe:
        raise ValueError('Incompatible geometries or probe order')
    return receipt, models


def cover(model: Model, *, plane: bool, budget: int = 65536) -> list:
    """Cover a box slice with binary splits, ball IDs and negative plane IDs."""
    sites = paths.Sites(model)
    box = bounding_box(model)
    xmax = max(F(0), box.upper[0]) if plane else F(0)
    tree: list[int | None] = []

    def visit(x, u, z, v):
        if len(tree) >= budget:
            raise ValueError('Unresolved coverage at subdivision budget')
        for i, (nx, _, nz, d) in enumerate(sites.planes):
            if min(nx * x, nx * u) + min(nz * z, nz * v) > d:
                tree.append(-1 - i)
                return
        # A single closed ball must contain the entire rectangle. The
        # farthest corner is obtained separately on each coordinate.
        for i, atom in enumerate(model.atoms):
            a, b, c = atom.center
            if (
                max(abs(a - x), abs(a - u)) ** 2
                + b * b
                + max(abs(c - z), abs(c - v)) ** 2
                <= sites.floor
            ):
                tree.append(i)
                return
        mid = ((x + u) / 2, F(0), (z + v) / 2)
        if sites.inside(mid) and all(
            _squared(mid, a.center) > sites.floor for a in model.atoms
        ):
            raise ValueError('Found an uncovered point')
        tree.append(None)
        if u - x > v - z:
            visit(x, mid[0], z, v)
            visit(mid[0], u, z, v)
        else:
            visit(x, u, z, mid[2])
            visit(x, u, mid[2], v)

    visit(F(0), xmax, box.lower[2], box.upper[2])
    return tree


def _cycle(parent, a, b):
    """Close a non-tree edge and strip the shared stem of both tree paths."""

    def ancestors(i):
        result = [i]
        while i in parent:
            i = parent[i]
            result.append(i)
        return result

    left, right = ancestors(a), ancestors(b)
    while len(left) > 1 and len(right) > 1 and left[-2] == right[-2]:
        left.pop()
        right.pop()
    return [*reversed(left), *right]


def inventory(vertices, edges) -> dict:
    """Assign sheet numbers and return a nonzero loop per conflicting component."""
    neighbors: dict[int, list[tuple[int, int]]] = {i: [] for i in vertices}
    for i, j, w in edges:
        if i not in neighbors or j not in neighbors or i == j:
            raise ValueError('Invalid graph endpoint')
        neighbors[i].append((j, w))
        neighbors[j].append((i, -w))
    components = 0
    labels = {}
    parent = {}
    loops = []
    for start in neighbors:
        if start in labels:
            continue
        components += 1
        labels[start] = 0
        queue = deque([start])
        witness = None
        while queue:
            i = queue.popleft()
            for j, w in neighbors[i]:
                value = labels[i] + w
                if j not in labels:
                    labels[j] = value
                    parent[j] = i
                    queue.append(j)
                elif value != labels[j] and witness is None:
                    witness = _cycle(parent, i, j)
                    if value < labels[j]:
                        witness.reverse()
        if witness:
            loops.append(witness)
    return dict(
        components=components,
        vertices=len(labels),
        edges=len(edges),
        rank=len(edges) - len(labels) + components,
        loops=loops,
        labels=sorted(labels.items()) if not loops else None,
    )


@dataclass
class Skeleton:
    """Hold vertex and edge scores above one strictly checked probe floor."""

    vertices: list[F]
    edges: list[tuple[int, int, int, F]]

    def at(self, d2: F, *, include_equal: bool = False) -> dict:
        """Keep exactly the allowed sites, including isolated vertices."""

        def allowed(score):
            return score > d2 or (include_equal and score == d2)

        return inventory(
            (i for i, d in enumerate(self.vertices) if allowed(d)),
            [(i, j, k) for i, j, k, d in self.edges if allowed(d)],
        )

    def widest(self) -> tuple[F, list[int]]:
        """Find the largest retained edge score allowing nonzero winding."""
        scores = sorted({d for *_, d in self.edges})
        lo, hi = -1, len(scores)
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if self.at(scores[mid], include_equal=True)['loops']:
                lo = mid
            else:
                hi = mid
        if lo < 0:
            raise ValueError('No winding witness above the floor')
        d2 = scores[lo]
        return d2, self.at(d2, include_equal=True)['loops'][0]


def score(sites: paths.Sites, points: list, edges: list) -> Skeleton:
    """Use full segments and exact ray crossings above the lower probe floor."""
    values = [min(_squared(p, a.center) for a in sites.model.atoms) for p in points]
    links = []
    for i, j in edges:
        if min(values[i], values[j]) <= sites.floor:
            continue
        d, _ = sites.limit(points[i], points[j], floor=sites.floor)
        if d is not None:
            step = paths._crossing(points[i], points[j])
            if step is None:
                raise ValueError('A free segment hits the axis')
            links.append((i, j, step, d))
    return Skeleton(values, links)


def check_loop(sites: paths.Sites, path: list) -> dict:
    """Accept only verified full circuits and check the reversed winding."""
    record = sites.measure(path, closed=True)
    winding = record['projection']['crossings']
    if not winding or paths.projection(path[::-1])['crossings'] != -winding:
        raise ArithmeticError('Missing or inconsistent winding')
    if not record['clear'] or not all(
        segment_is_free(sites.model, a, b) for a, b in zip(path, path[1:])
    ):
        raise ArithmeticError('Blocked circuit')
    return record


@attributed('geometry', route='benchlab')
def replay() -> dict:
    """Build and check the winding threshold before reading any supplied curve."""
    receipt, (low, high) = inputs()
    axis = cover(low, plane=False)
    plane = cover(high, plane=True)
    print('coverage nodes', len(axis), len(plane), round(process_time(), 2), flush=True)
    small, large = paths.Sites(low), paths.Sites(high)
    points, edges, supports = clipped.skeleton(small)
    print('skeleton', len(points), len(edges), round(process_time(), 2), flush=True)
    graph = score(small, points, edges)
    first, second = graph.at(small.floor), graph.at(large.floor)
    for row, profile in zip((first, second), receipt['profiles'], strict=True):
        print(
            'components, rank, winding',
            row['components'],
            row['rank'],
            len(row['loops']),
            flush=True,
        )
        if (
            row['components'] != profile['reference_regions']
            or profile['reference_openings']
        ):
            raise ArithmeticError('Review partition against the physical reference')
    if not first['loops'] or second['loops']:
        raise ArithmeticError('Review winding against the physical reference')
    limit, cycle = graph.widest()
    strict = graph.at(limit)
    if strict['loops'] or not small.floor < limit <= large.floor:
        raise ArithmeticError('Failed strict upper test')
    raw = [points[i] for i in cycle]
    selected = paths.shorten(small, raw, limit)
    original = check_loop(small, raw)
    final = check_loop(small, selected)
    if original['projection']['crossings'] != final['projection']['crossings'] or any(
        F(m['d2_nm2']) != limit for m in (original, final)
    ):
        raise ArithmeticError('Different winding or unresolved threshold')
    at_high = large.measure(selected, closed=True)
    if at_high['clear']:
        raise ArithmeticError('Conflicting upper probe result')
    print(
        'selected',
        len(raw) - 1,
        len(selected) - 1,
        10 * float(F(final['length_nm'][0])),
        10 * float(F(final['capacity_nm'][0])),
        final['atoms'],
        round(process_time(), 2),
        flush=True,
    )
    known = [decode_point(p) for p in receipt['profiles'][0]['loop']['path_nm']]
    return dict(
        schema='topomt.benchlab.toroidal-circuit/1',
        length_unit='nm',
        protocol_sha256=PROTOCOL,
        reference_sha256=REFERENCE,
        models=[low.digest, high.digest],
        axis=axis,
        plane=plane,
        supports=supports,
        vertices=len(points),
        edges=len(edges),
        profiles=[first, second],
        bound=_bound(small.radius, limit),
        strict=strict,
        stations=cycle,
        original=original,
        selected=final,
        clear_at_high=at_high['segments_clear'],
        reference=check_loop(small, known),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, replay())
