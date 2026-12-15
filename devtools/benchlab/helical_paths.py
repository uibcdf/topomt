"""Compare whole-segment aperture, travel and projected turns in a uniform tube."""

from collections import defaultdict
from fractions import Fraction as F
from heapq import heapify, heappop, heappush
from math import atan2, isqrt, lcm, tau

from devtools.benchlab import corridor_path as route
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _exact, _sqrt
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.polytope import _integer_coordinates
from topomt._ackredit import attributed


def _crossing(a, b):
    x, y = a[:2]
    u, v = b[:2]
    area = x * v - u * y
    if not area and x * u + y * v <= 0:
        return None
    if y < 0 <= v and area > 0:
        return 1
    if v < 0 <= y and area < 0:
        return -1
    return 0


def _axis(a, b):
    x, y = a[:2]
    u, v = b[:2]
    dx, dy = u - x, v - y
    d = dx * dx + dy * dy
    t = min(1, max(0, -(dx * x + dy * y) / d)) if d else 0
    return (x + t * dx) ** 2 + (y + t * dy) ** 2


def projection(path: list) -> dict:
    """Count signed positive-x ray crossings, with no angle on the z axis."""
    distance = min(_axis(a, b) for a, b in zip(path, path[1:]))
    if not distance:
        return dict(axis_distance2_nm2='0', crossings=None, turns=None)
    count = sum(_crossing(a, b) for a, b in zip(path, path[1:]))

    def angle(p):
        return atan2(p[1], p[0]) % tau

    return dict(
        axis_distance2_nm2=str(distance),
        crossings=count,
        turns=count + (angle(path[-1]) - angle(path[0])) / tau,
    )


class Sites:
    """Exact uniform-radius segment queries on one model in nm."""

    def __init__(self, model: Model):
        self.model = model
        self.planes = domain_planes(model)
        (self.radius,) = {a.radius for a in model.atoms}
        self.floor = (self.radius + model.probe) ** 2
        self.scale = lcm(*(x.denominator for a in model.atoms for x in a.center))
        self.xyz = [tuple(int(x * self.scale) for x in a.center) for a in model.atoms]

    def inside(self, p: tuple) -> bool:
        """Check membership in the original closed hull."""
        (x, y, z), d = _integer_coordinates(p)
        return all(i * x + j * y + k * z <= w * d for i, j, k, w in self.planes)

    def limit(self, a: tuple, b: tuple, *, floor: F | None = None) -> tuple:
        """Find nearest squared center distance and all ties, or prune at floor."""
        scale = lcm(self.scale, *(x.denominator for x in (*a, *b)))
        m = scale // self.scale
        x, y, z = [int(q * scale) for q in a]
        dx, dy, dz = [int((v - u) * scale) for u, v in zip(a, b)]
        length = dx * dx + dy * dy + dz * dz
        if not length:
            raise ValueError('Repeated station')
        # Multiply the entire squared-distance quadratic by length. The
        # minimizing numerator t is clamped before comparing integer scores.
        den = length * scale * scale
        stop = -1 if floor is None else (floor.numerator * den) // floor.denominator
        best = None
        hits: dict[int, list[int]] = {}
        for index, (i, j, k) in enumerate(self.xyz):
            u, v, w = i * m - x, j * m - y, k * m - z
            proj = u * dx + v * dy + w * dz
            t = 0 if proj < 0 else min(proj, length)
            score = (u * u + v * v + w * w) * length + t * (t - 2 * proj)
            if score <= stop:
                return None, {}
            if best is None or score < best:
                best = score
                hits.clear()
            if score == best:
                hits.setdefault(t, []).append(self.model.atoms[index].source_id)
        if best is None:
            raise ValueError('No sites')
        return F(best, den), {F(t, length): sorted(ids) for t, ids in hits.items()}

    @attributed('geometry', route='benchlab', retain=False)
    def measure(self, path: list, *, closed: bool = False) -> dict:
        """Measure a polyline without sampling its segments."""
        path = list(map(point, path))
        if (
            len(path) < (4 if closed else 2)
            or (path[0] == path[-1]) != closed
            or not all(self.inside(p) for p in path)
        ):
            raise ValueError('Invalid path closure, station count or hull membership')
        arc = _exact(0)
        minimum = None
        limits: list[dict] = []
        clear = []
        for i, (a, b) in enumerate(zip(path, path[1:])):
            d2, hits = self.limit(a, b)
            clear.append(d2 > self.floor)
            length = _sqrt(_squared(a, b), 192)
            if minimum is None or d2 < minimum:
                minimum = d2
                limits.clear()
            if d2 == minimum:
                for t, ids in sorted(hits.items()):
                    limits.append(
                        dict(
                            segment=i,
                            t=str(t),
                            atoms=ids,
                            arc_nm=route._pair(arc + length * _exact(t)),
                        )
                    )
            arc += length
        if minimum is None:
            raise ValueError('No segments')
        capacity = _sqrt(minimum, 192) - _exact(self.radius)
        chord = _sqrt(_squared(path[0], path[-1]), 192)
        return dict(
            points_nm=route._points(path),
            clear=all(clear),
            segments_clear=clear,
            d2_nm2=str(minimum),
            capacity_nm=route._pair(capacity),
            length_nm=route._pair(arc),
            chord_nm=route._pair(chord),
            tortuosity=None if closed else route._pair(arc / chord),
            limits=limits,
            atoms=sorted({i for h in limits for i in h['atoms']}),
            projection=projection(path),
        )


class Network:
    """Rank a finite set of permitted chords with independent objectives."""

    def __init__(self):
        self.edges: dict[int, list[tuple]] = defaultdict(list)

    def link(self, i: int, j: int, a: tuple, b: tuple, capacity2: F) -> None:
        """Store a reversible edge with exact capacity and rounded-up length."""
        d2 = _squared(a, b)
        if not d2:
            raise ValueError('Repeated station')
        # Quantize the search cost only. Report interval lengths separately.
        cost = isqrt((d2.numerator * 10**24 - 1) // d2.denominator) + 1
        self.edges[i].append((j, capacity2, cost, _crossing(a, b)))
        self.edges[j].append((i, capacity2, cost, _crossing(b, a)))

    def _widest(self, start, end):
        queue = [(-d, j) for j, d, _, _ in self.edges[start]]
        heapify(queue)
        seen = {start}
        while queue:
            neg, i = heappop(queue)
            if i in seen:
                continue
            if i == end:
                return -neg
            seen.add(i)
            for j, d, _, _ in self.edges[i]:
                if j not in seen:
                    heappush(queue, (max(neg, -d), j))
        return None

    def _short(self, start, end, threshold, split):
        queue = [(0, start, 0, (start,))]
        seen = set()
        result = {}
        while queue:
            cost, i, c, path = heappop(queue)
            if (i, c) in seen:
                continue
            seen.add((i, c))
            if i == end:
                if len(set(path)) == len(path):
                    result[c] = list(path)
                if not split:
                    break
                continue
            for j, d, length, step in self.edges[i]:
                if j == start or d < threshold or (split and step is None):
                    continue
                turns = c + step if split else 0
                if abs(turns) <= 3 and (j, turns) not in seen:
                    heappush(queue, (cost + length, j, turns, (*path, j)))
        return result

    def paths(self, start: int, end: int) -> dict:
        """Keep widest, shortest and bounded ray-count proposals separately."""
        d = self._widest(start, end)
        if d is None:
            return {}
        result = dict(
            length=self._short(start, end, 0, False)[0],
            widest=self._short(start, end, d, False)[0],
        )
        result.update(
            {f'ray_{k}': v for k, v in self._short(start, end, 0, True).items()}
        )
        return result


def shorten(sites: Sites, path: list, minimum: F | None = None) -> list:
    """Take farthest visible forward steps without changing the ray count."""
    counts = [0]
    for a, b in zip(path, path[1:]):
        step = _crossing(a, b)
        if step is None:
            return path
        counts.append(counts[-1] + step)
    result = [path[0]]
    i = 0
    while i + 1 < len(path):
        for j in range(len(path) - 1, i, -1):
            if _crossing(path[i], path[j]) != counts[j] - counts[i]:
                continue
            d, _ = sites.limit(path[i], path[j], floor=sites.floor)
            if d is not None and (minimum is None or d >= minimum):
                result.append(path[j])
                i = j
                break
        else:
            raise ValueError('A seed edge violates the required threshold')
    return result


def proposals(sites: Sites, vertices: dict, faces: dict, ends: list) -> dict:
    """Connect held endpoints to a finite network of empty-sphere centers."""
    start, end = -1, -2
    coords = {**vertices, start: ends[0], end: ends[1]}
    graph = Network()

    def link(i, j):
        a, b = coords[i], coords[j]
        if a == b:
            return
        d, _ = sites.limit(a, b, floor=sites.floor)
        if d is not None:
            graph.link(i, j, a, b, d)

    for pair in faces.values():
        if len(pair) == 2 and all(i in vertices for i in pair):
            link(*pair)
    link(start, end)
    for i in vertices:
        link(start, i)
        link(i, end)
    selected = graph.paths(start, end)
    trials = {}
    for name, ids in selected.items():
        path = [coords[i] for i in ids]
        original = sites.measure(path)
        minimum = F(original['d2_nm2']) if name == 'widest' else None
        final = sites.measure(shorten(sites, path, minimum))
        if (
            not original['clear']
            or not final['clear']
            or original['projection']['crossings'] != final['projection']['crossings']
        ):
            raise ArithmeticError('Invalid shortcut')
        trials[name] = dict(vertices=ids[1:-1], original=original, metrics=final)
    return dict(
        edges=sum(map(len, graph.edges.values())) // 2,
        connectors=[len(graph.edges[i]) for i in (start, end)],
        trials=trials,
    )
