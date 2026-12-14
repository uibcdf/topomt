"""Bound the widest probe in a transverse aperture of a fixed corridor."""

from fractions import Fraction as F
from heapq import heappop, heappush
from itertools import product
from math import isqrt, lcm

from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from devtools.reference_validator.verify.polytope import _cross, _dot
from topomt._ackredit import attributed

GRID = 1 << 18
GAP = F(1, 10000)


def _minus(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def _frame(secant):
    n = tuple(round(t * (1 << 30)) for t in point(secant))
    if not any(n):
        raise ValueError('Unresolved direction')
    if next(t for t in n if t) < 0:
        n = tuple(-t for t in n)
    k = min(range(3), key=lambda i: abs(n[i]))
    u = _cross(n, tuple(int(i == k) for i in range(3)))
    v = _cross(n, u)

    def unit(w):
        denominator = isqrt((_dot(w, w) << 60) - 1) + 1
        return point([F(t << 30, denominator) for t in w])

    return n, unit(u), unit(v)


class _Window:
    """Evaluate squared distances on one integer lattice in a rational plane."""

    def __init__(self, model, seed, secant, half):
        self.normal, u, v = _frame(secant)
        steps = [tuple(t * half / GRID for t in w) for w in (u, v)]
        values = [*seed, *steps[0], *steps[1], model.probe]
        for atom in model.atoms:
            values.extend((*atom.center, atom.radius))
        self.scale = lcm(1 << 48, *(x.denominator for x in values))

        def integer(p):
            return tuple(int(x * self.scale) for x in p)

        self.seed = integer(seed)
        self.u, self.v = map(integer, steps)
        self.a, self.b = _dot(self.u, self.u), _dot(self.v, self.v)
        self.probe = int(model.probe * self.scale)
        # Group equal radii so only the nearest squared distance of each
        # radius class needs a square root.
        self.groups: dict[int, list[tuple[int, int, int]]] = {}
        for atom in model.atoms:
            q = _minus(self.seed, integer(atom.center))
            r = int(atom.radius * self.scale)
            self.groups.setdefault(r, []).append(
                (_dot(q, q), 2 * _dot(q, self.u), 2 * _dot(q, self.v))
            )
        self.planes = []
        for plane in domain_planes(model):
            x, y = _dot(plane, self.u), _dot(plane, self.v)
            z = _dot(plane, self.seed) - plane[3] * self.scale
            if z + (abs(x) + abs(y)) * GRID > 0:
                self.planes.append((x, y, z))

    def position(self, i, j):
        return point(
            [
                F(s + i * u + j * v, self.scale)
                for s, u, v in zip(self.seed, self.u, self.v, strict=True)
            ]
        )

    def bounds(self, i, j, h, k):
        """Return a feasible-center lower bound and a full rectangle upper bound."""
        inside = True
        for x, y, z in self.planes:
            t = x * i + y * j + z
            if t > abs(x) * h + abs(y) * k:
                return None, None
            if t > 0:
                inside = False
        base = self.a * i * i + self.b * j * j
        extra = self.a * h * h + self.b * k * k
        di, dj = 2 * self.a * i, 2 * self.b * j
        low, high = [], []
        for radius, atoms in self.groups.items():
            nearest, farthest = [], []
            for c, x, y in atoms:
                d2 = c + x * i + y * j + base
                nearest.append(d2)
                # Orthogonality separates the two farthest-corner choices.
                farthest.append(d2 + abs(x + di) * h + abs(y + dj) * k + extra)
            low.append(isqrt(min(nearest)) - radius)
            high.append(isqrt(min(farthest)) + 1 - radius)
        return min(low) if inside else None, min(high)

    def sealed(self, i, j, h, k):
        """Cover a whole edge by excluded or exterior dyadic subedges."""
        lower, upper = self.bounds(i, j, h, k)
        if upper is None or upper <= self.probe:
            return True
        if (lower is not None and lower > self.probe) or max(h, k) <= 1:
            return False
        x, y = h // 2, k // 2
        return all(self.sealed(i + s * x, j + s * y, x, y) for s in (-1, 1))

    def perimeter(self):
        return all(
            self.sealed(*edge)
            for s in (-GRID, GRID)
            for edge in ((s, 0, 0, GRID), (0, s, GRID, 0))
        )


def _search(window, budget):
    first, upper = window.bounds(0, 0, GRID, GRID)
    best = first
    location = (0, 0)
    heap = [(-upper, 0, 0, GRID)]
    splits = 0
    while splits < budget and -heap[0][0] - best > window.scale * GAP:
        if heap[0][3] == 1:
            break
        _, i, j, h = heappop(heap)
        h //= 2
        for x, y in product((i - h, i + h), (j - h, j + h)):
            low, high = window.bounds(x, y, h, h)
            if high is None or high < best:
                continue
            if low is not None and low > best:
                best, location = low, (x, y)
            heappush(heap, (-high, x, y, h))
        splits += 1
    cells = sorted([i, j, h] for neg, i, j, h in heap if -neg >= best)
    return first, best, -heap[0][0], location, cells, splits


def coordinates(row: dict) -> tuple:
    """Recover the sampled point from its exact coordinates in nm."""
    return point(list(map(F, row['candidate_nm'])))


@attributed('geometry', route='benchlab', retain=False)
def station(
    model: Model, seed: tuple, secant: tuple, *, half: F = F(2, 5), budget: int = 4096
) -> dict:
    """Bound maximum sphere radius near a free point in a normal plane.

    Search a square with nominal half-width in nm. Certification requires
    an excluded perimeter, a clear path from the seed and a resolved gap.
    The retained cells cover possible square maximizers, including ties.
    """
    seed = point(seed)
    if (
        not model.atoms
        or not point_is_free(model, seed)
        or half <= 0
        or not isinstance(budget, int)
        or not 0 <= budget <= 4096
    ):
        raise ValueError('Expected a free seed, obstacles and valid search limits')
    w = _Window(model, seed, secant, F(half))
    first, best, upper, loc, cells, splits = _search(w, budget)
    candidate = w.position(*loc)
    connected = segment_is_free(model, seed, candidate)
    sealed = w.perimeter()
    low = best if connected else first
    return dict(
        seed_nm=list(map(str, seed)),
        normal=list(w.normal),
        half_nm=str(half),
        candidate_nm=list(map(str, candidate)),
        bounds_nm=[str(F(v, w.scale)) for v in (low, upper)],
        connected=connected,
        perimeter_closed=sealed,
        splits=splits,
        possible_cells=cells,
        resolved=connected and sealed and upper - low <= GAP * w.scale,
    )


def _interior_clear(model, a, b, c):
    normal = _cross(_minus(b, a), _minus(c, a))
    area2 = _dot(normal, normal)
    if not area2:
        return True
    edges = [(p, _cross(normal, _minus(q, p))) for p, q in ((a, b), (b, c), (c, a))]
    for atom in model.atoms:
        q = atom.center
        if _dot(normal, _minus(q, a)) ** 2 > (model.probe + atom.radius) ** 2 * area2:
            continue
        # The projection onto the plane preserves each edge half-space sign.
        if all(_dot(inward, _minus(q, p)) >= 0 for p, inward in edges):
            return False
    return True


def triangle_is_free(model: Model, a: tuple, b: tuple, c: tuple) -> bool:
    """Check a filled triangle, including degenerate sides and tangency."""
    return all(
        segment_is_free(model, p, q) for p, q in ((a, b), (a, c), (b, c))
    ) and _interior_clear(model, a, b, c)


def strip_is_free(model: Model, before: list[tuple], after: list[tuple]) -> bool:
    """Prove a fixed-end deformation by checking two triangles per span."""
    if (
        len(before) != len(after)
        or len(before) < 2
        or before[0] != after[0]
        or before[-1] != after[-1]
    ):
        raise ValueError('Expected corresponding vertices and common ends')
    for i in range(1, len(before)):
        a, b = before[i - 1 : i + 1]
        c, d = after[i - 1 : i + 1]
        if not triangle_is_free(model, a, b, d) or not triangle_is_free(model, a, c, d):
            return False
    return True
