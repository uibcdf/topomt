"""Exact section and route support for optional channel motif queries."""

from fractions import Fraction as F
from itertools import pairwise
from math import isqrt

from .core._homogeneous import clear_between_free_ends, homogeneous, power_numerator
from .core.opening_area import _planar_integrals
from .core.probe_regions import cross, dot, height, sub
from .core.section_partition import SectionAtlas, integer_plane


def witness(row):
    return tuple(map(F, row['witness_nm']))


def ray(point, direction, distance):
    return tuple(x + distance * v for x, v in zip(point, direction, strict=True))


def squared(a, b):
    d = sub(a, b)
    return dot(d, d)


def length_upper(q):
    scale = 1 << 64
    numerator = q.numerator * scale**2
    i = isqrt(numerator // q.denominator)
    return F(i + (i * i * q.denominator != numerator), scale)


def unit(direction):
    length = length_upper(dot(direction, direction))
    return tuple(v / length for v in direction)


def rounded(point):
    scale = 1 << 40
    return tuple(F(round(x * scale), scale) for x in point)


def _clear_segment(atlas, left, right, radius):
    """Check the closed segment against every ball that can reach its box."""
    low = tuple(
        min(a // left[3], b // right[3]) - radius
        for a, b in zip(left[:3], right[:3], strict=True)
    )
    high = tuple(
        max(-(-a // left[3]), -(-b // right[3])) + radius
        for a, b in zip(left[:3], right[:3], strict=True)
    )
    for i in atlas._box_sites(low, high):
        c, w = atlas.xyz[i], atlas.weights[i]
        if (
            (start := power_numerator(left, c, w)) <= 0
            or power_numerator(right, c, w) <= 0
            or not clear_between_free_ends(left, right, c, start)
        ):
            return False
    return True


def _compare_clearance(left, right):
    """Compare radius minus distance without rounding square roots."""
    b, d = left
    c, e = right
    delta = b - c
    if delta < 0:
        return -_compare_clearance(right, left)
    if not delta:
        return e - d
    remainder = d - e - delta**2
    return 1 if remainder < 0 else 4 * delta**2 * e - remainder**2


class ChannelGeometry:
    """Reuse strict steric support for proposed paths, cuts and mouth seeds."""

    def __init__(self, data):
        network = data.network
        self.probe = F(data.dfn.query.probe_radius)
        self.sections = SectionAtlas(network, self.probe)
        self.atlas = self.sections.atlas
        self._radius = max(self.atlas.radii)
        self.original = {
            int(i): (tuple(map(F, p)), F(r))
            for i, p, r in zip(
                network.atom_indices_map,
                network.atom_coords,
                network.atom_radii,
                strict=True,
            )
        }

    def scaled(self, p):
        return tuple(x * self.atlas.scale for x in p)

    def heights(self, p):
        x = self.scaled(p)
        return tuple(height(plane, x) for plane in self.sections.hull_planes)

    def interior(self, p):
        return max(self.heights(p)) < 0

    def free(self, p):
        h = homogeneous(self.scaled(p))
        return all(
            power_numerator(h, self.atlas.xyz[i], self.atlas.weights[i]) > 0
            for i in self.atlas.sites
        )

    def clear_edge(self, left, right):
        return _clear_segment(self.atlas, left, right, self._radius)

    def path_is_clear(self, points):
        exact = [homogeneous(self.scaled(p)) for p in points]
        return all(self.clear_edge(a, b) for a, b in pairwise(exact))

    def seed(self, graph, opening):
        best = None
        for pid in sorted(graph['openings'][opening - 1]['patch_ids']):
            point = witness(graph['patches'][pid])
            worst = None
            for p, r in self.original.values():
                score = (r, squared(point, p))
                if worst is None or _compare_clearance(score, worst) > 0:
                    worst = score
            if best is None or _compare_clearance(worst, best) < 0:
                best, result = worst, (pid, point)
        if best is None:
            raise ValueError('A strict opening requires a free boundary witness')
        return result

    def section(self, point, normal):
        plane = integer_plane(normal, dot(normal, self.scaled(point)))
        polygon = self.sections.plane_polygon(plane)
        support = self.atlas.polygon(polygon)
        areas, moments = _planar_integrals(self.atlas, polygon, support, first=True)
        return support, areas, moments

    def patch_center(self, support, key, point, normal, area, moments):
        lo, hi = area
        if lo <= 0:
            return None
        center = []
        for a, b in moments:
            quotients = (a / lo, a / hi, b / lo, b / hi)
            center.append((min(quotients) + max(quotients)) / 2)
        candidate = rounded(center)
        offset = dot(normal, sub(point, candidate)) / dot(normal, normal)
        p = ray(candidate, normal, offset)
        if max(self.heights(p)) > 0 or not self.free(p):
            return None
        return p if support.locate_free(self.scaled(p)) == key else None

    def mouth_frame(self, graph, opening):
        faces = {
            tuple(sorted(graph['patches'][i]['atom_indices']))
            for i in graph['openings'][opening - 1]['patch_ids']
        }
        normals = []
        for face in sorted(faces):
            a, b, c = (self.original[i][0] for i in face)
            scaled = [self.scaled(p) for p in (a, b, c)]
            (hull,) = [
                n
                for n, d in self.sections.hull_planes
                if all(dot(n, p) == d for p in scaled)
            ]
            vector = cross(sub(b, a), sub(c, a))
            normals.append(
                tuple(-v for v in vector) if dot(vector, hull) > 0 else vector
            )
        inward = tuple(map(sum, zip(*normals, strict=True)))
        length = max(map(abs, inward))
        if not length:
            return None
        normal = tuple(F(round(v / length * (1 << 24))) for v in inward)
        if any(dot(normal, n) <= 0 for n in normals):
            return None
        pid, seed = self.seed(graph, opening)
        if any(
            level == 0 and dot(n, normal) >= 0
            for (n, _), level in zip(
                self.sections.hull_planes, self.heights(seed), strict=True
            )
        ):
            return None
        return pid, seed, normal
