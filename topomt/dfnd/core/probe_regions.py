"""Strict probe-center regions on edges, triangles and atomic tetrahedra.

Coordinates are lifted from binary64 nm to a common integer lattice. All
constructed points and all signs are rational. The public result converts
witnesses back to exact rational nm.
"""

from bisect import bisect_right
from collections import OrderedDict, defaultdict
from fractions import Fraction
from itertools import combinations
from math import lcm

from ._homogeneous import planar_skeletons


def sub(a, b):
    return a[0] - b[0], a[1] - b[1], a[2] - b[2]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def along(a, b, t):
    return tuple(x + t * (y - x) for x, y in zip(a, b))


def height(plane, x):
    return dot(plane[0], x) - plane[1]


class Partition:
    """Disjoint sets that also retain singletons."""

    def __init__(self, keys=()):
        self.parent = {key: key for key in keys}

    def root(self, key):
        while self.parent[key] != key:
            self.parent[key] = self.parent[self.parent[key]]
            key = self.parent[key]
        return key

    def join(self, a, b):
        self.parent[self.root(a)] = self.root(b)

    def groups(self):
        groups = defaultdict(list)
        for key in self.parent:
            groups[self.root(key)].append(key)
        return list(groups.values())


def _cap(points, normal):
    """Order the vertices of a plane section by its exact planar convex hull."""
    if len(points) <= 2:
        return tuple(sorted(points))
    omit = max(range(3), key=lambda i: abs(normal[i]))
    i, j = (k for k in range(3) if k != omit)
    ordered = sorted(points, key=lambda p: (p[i], p[j]))

    def half(chain):
        result = []
        for c in chain:
            while len(result) >= 2:
                a, b = result[-2:]
                if (b[i] - a[i]) * (c[j] - a[j]) > (b[j] - a[j]) * (c[i] - a[i]):
                    break
                result.pop()
            result.append(c)
        return result[:-1]

    return tuple(half(ordered) + half(reversed(ordered)))


def _clip(facets, plane, spatial):
    """Clip an interval, polygon or convex polyhedron, including tangent cuts."""
    values = {p: height(plane, p) for face in facets for p in face}
    if max(values.values()) <= 0:
        return facets
    if min(values.values()) > 0:
        return ()
    result = []
    section = set()
    for face in facets:
        new = []
        for a, b in zip(face[-1:] + face[:-1], face):
            u, v = values[a], values[b]
            if u * v < 0:
                point = along(a, b, Fraction(u, u - v))
                new.append(point)
                section.add(point)
            if v <= 0:
                new.append(b)
                if v == 0:
                    section.add(b)
        if new:
            result.append(tuple(dict.fromkeys(new)))
    if spatial and section:
        result.append(_cap(section, plane[0]))
    return result


def _clipped_skeletons(corners, cuts, spatial):
    """Yield vertices and edges of each convex power cell on a single support."""
    if not spatial:
        yield from planar_skeletons(corners, cuts)
        return
    facets = tuple(combinations(corners, 3))
    for planes in cuts:
        cell = facets
        for plane in planes:
            cell = _clip(cell, plane, spatial)
            if not cell:
                break
        vertices = tuple(sorted({p for face in cell for p in face}))
        edges = {
            tuple(sorted((a, b)))
            for face in cell
            for a, b in zip(face[-1:] + face[:-1], face)
            if a != b
        }
        yield vertices, edges


def _free_skeleton(atlas, corners, owners, cuts, spatial):
    """Label free vertices by the smallest point of their connected component."""
    cells = {}
    partition = Partition()
    for i, (vertices, edges) in zip(
        owners, _clipped_skeletons(corners, cuts, spatial), strict=True
    ):
        if not vertices:
            continue
        cells[i] = vertices
        free = {p for p in vertices if atlas.power(p, i) > 0}
        for p in free:
            partition.parent.setdefault(p, p)
        for a, b in edges:
            if a in free and b in free and partition.root(a) != partition.root(b):
                if atlas.clear_segment(a, b, i):
                    partition.join(a, b)
    labels = {}
    for group in partition.groups():
        witness = min(group)
        labels.update((v, witness) for v in group)
    return cells, labels


class PowerSupport:
    """Connected free pieces of a convex simplex, with strict point location."""

    def __init__(self, atlas, corners, values, spatial):
        self.atlas = atlas
        # A closed ball that contains every corner contains the whole convex
        # support, even when its atom is outside that support.
        if not values or any(max(row) <= 0 for row in values.values()):
            self.cells, self.labels, self.pieces = {}, {}, ()
            return
        # Power differences are affine. Strict dominance at all corners removes
        # an owner throughout this simplex, including its entire boundary.
        owners = []
        for i in sorted(values, key=lambda k: sum(values[k])):
            if not any(
                all(x < y for x, y in zip(values[j], values[i])) for j in owners
            ):
                owners.append(i)

        def planes(i):
            for j in owners:
                if any(x > y for x, y in zip(values[i], values[j])):
                    yield atlas.bisector(i, j)

        self.cells, self.labels = _free_skeleton(
            atlas, corners, owners, (planes(i) for i in owners), spatial
        )
        self.pieces = tuple(sorted(set(self.labels.values())))

    def locate_free(self, point):
        """Locate a witness already certified free on a contained support."""
        if len(self.pieces) == 1:
            return self.pieces[0]
        return self.locate(point)

    def locate(self, point):
        if point in self.labels:
            return self.labels[point]
        if not self.pieces:
            raise ValueError(
                'Point location requires a strictly free point on the support'
            )
        atlas = self.atlas
        i = min(self.cells, key=lambda j: (atlas.power(point, j), j))
        if atlas.power(point, i) <= 0:
            raise ValueError(
                'Point location requires a strictly free point on the support'
            )
        # The segment to a vertex maximizing this radial functional stays
        # outside the ball and inside the convex cell, even on a power bisector.
        radial = sub(point, atlas.xyz[i])
        vertex = max(self.cells[i], key=lambda p: dot(radial, p))
        return self.labels[vertex]


class ProbeAtlas:
    """A single probe on one atomic selection. Shared supports are built once."""

    def __init__(self, coordinates, radii, probe):
        coordinates = [tuple(Fraction(x) for x in row) for row in coordinates]
        expanded = [Fraction(r) + Fraction(probe) for r in radii]
        self.scale = lcm(
            *(x.denominator for row in [*coordinates, expanded] for x in row)
        )
        self.xyz = [tuple(int(x * self.scale) for x in row) for row in coordinates]
        self.radii = [int(r * self.scale) for r in expanded]
        self.weights = [r * r for r in self.radii]
        self.edge_lengths2 = {}
        # At coincident centers only the largest expanded obstacle matters.
        strongest = {}
        for i, center in enumerate(self.xyz):
            if (
                center not in strongest
                or self.weights[i] > self.weights[strongest[center]]
            ):
                strongest[center] = i
        self.sites = tuple(strongest.values())
        self.site_order = {site: rank for rank, site in enumerate(self.sites)}
        self.constants = [dot(c, c) - w for c, w in zip(self.xyz, self.weights)]
        # Bound retained all-atom power vectors on larger selections. Eviction
        # only repeats an exact evaluation and can never change a predicate.
        self.corner_powers = OrderedDict()
        self.max_corner_rows = max(4, 65_536 // len(self.sites))
        self.supports = {}

    def power(self, p, i):
        d = sub(p, self.xyz[i])
        return dot(d, d) - self.weights[i]

    def bisector(self, i, j):
        return tuple(2 * v for v in sub(self.xyz[j], self.xyz[i])), self.constants[
            j
        ] - self.constants[i]

    def clear_segment(self, a, b, i):
        d, radial = sub(b, a), sub(a, self.xyz[i])
        length2, toward = dot(d, d), -dot(d, radial)
        if toward <= 0 or toward >= length2:
            return True  # Both endpoints are already strictly free.
        return (dot(radial, radial) - self.weights[i]) * length2 > toward * toward

    def witnesses_nm(self, point):
        return [str(Fraction(x, self.scale)) for x in point]

    def _lower_power_sites(self, point, vertex):
        """Yield sites strictly below the vertex power at a rational point."""
        # The common |point|² cancels. Clear the three denominators only once
        # so comparing any additional atom requires integer arithmetic alone.
        den = lcm(*(x.denominator for x in point))
        twice_point = tuple(2 * x.numerator * (den // x.denominator) for x in point)
        threshold = dot(twice_point, self.xyz[vertex]) - den * self.constants[vertex]
        for i in self.sites:
            if dot(twice_point, self.xyz[i]) - den * self.constants[i] > threshold:
                yield i

    def _corner_row(self, v):
        if v in self.corner_powers:
            self.corner_powers.move_to_end(v)
        else:
            if len(self.corner_powers) >= self.max_corner_rows:
                self.corner_powers.popitem(last=False)
            powers = {i: self.power(self.xyz[v], i) for i in self.sites}
            ranked = sorted((value, i) for i, value in powers.items())
            self.corner_powers[v] = powers, ranked
        return self.corner_powers[v]

    def _edge_length2(self, a, b):
        key = (a, b) if a < b else (b, a)
        if key not in self.edge_lengths2:
            delta = sub(self.xyz[a], self.xyz[b])
            self.edge_lengths2[key] = dot(delta, delta)
        return self.edge_lengths2[key]

    def _boundary_covered(self, ids):
        """Certify an entire atomic edge or triangle using its vertex balls."""
        a, b = ids[:2]
        ab = self._edge_length2(a, b)
        ra, rb = self.radii[a], self.radii[b]
        if len(ids) == 2:
            return ab <= (ra + rb) ** 2
        c = ids[2]
        ac, bc = self._edge_length2(a, c), self._edge_length2(b, c)
        rc = self.radii[c]
        wa, wb, wc = self.weights[a], self.weights[b], self.weights[c]
        if max(ab, ac) <= wa or max(ab, bc) <= wb or max(ac, bc) <= wc:
            return True
        if ab > (ra + rb) ** 2 or ac > (ra + rc) ** 2 or bc > (rb + rc) ** 2:
            return False
        # The barycentric mean of the vertex powers is a concave quadratic
        # bounding their minimum from above. Its maximum on each edge is
        # nonpositive when the endpoint balls overlap. Only an interior
        # equal-power point can then give a positive maximum on the triangle.
        twice_dot = ab + ac - bc  # twice the scalar product AB · AC
        determinant = 4 * ab * ac - twice_dot * twice_dot
        x, y = ab + wa - wb, ac + wa - wc
        bary_b, bary_c = 2 * ac * x - twice_dot * y, 2 * ab * y - twice_dot * x
        if (
            determinant == 0
            or bary_b <= 0
            or bary_c <= 0
            or bary_b + bary_c >= determinant
        ):
            return True
        return ac * x * x - twice_dot * x * y + ab * y * y <= determinant * wa

    def _build(self, ids):
        corners = tuple(self.xyz[v] for v in ids)
        if len(ids) in (2, 3) and self._boundary_covered(ids):
            return PowerSupport(self, corners, {}, False)
        return PowerSupport(
            self, corners, self._corner_values(ids, corners), len(ids) == 4
        )

    def _corner_values(self, ids, corners):
        rows = [self._corner_row(v) for v in ids]
        # One vertex atom has power <= upper at every corner. If a site's
        # power exceeds upper at all corners, their affine power difference
        # is strictly positive throughout the simplex. Keep exact ties.
        upper = min(max(self.power(p, i) for p in corners) for i in ids)
        candidates = set()
        for _, ranked in rows:
            stop = bisect_right(ranked, (upper, len(self.xyz)))
            candidates.update(i for _, i in ranked[:stop])
        return {
            i: tuple(row[i] for row, _ in rows)
            for i in sorted(candidates, key=self.site_order.__getitem__)
        }

    def polygon(self, corners):
        """Strict pieces of a constructed planar overlap, with no new atomic sites."""
        values = {i: tuple(self.power(p, i) for p in corners) for i in self.sites}
        return PowerSupport(self, corners, values, False)

    def support(self, ids):
        if ids not in self.supports:
            self.supports[ids] = self._build(ids)
        return self.supports[ids]

    def planes(self, ids):
        planes = {}
        for i in ids:
            face = tuple(j for j in ids if j != i)
            a, b, c = (self.xyz[j] for j in face)
            normal = cross(sub(b, a), sub(c, a))
            side = dot(normal, sub(self.xyz[i], a))
            if side == 0:
                return {}
            if side > 0:
                normal = tuple(-v for v in normal)
            planes[face] = normal, dot(normal, a)
        return planes

    def _center_numerators(self, ids):
        origin = self.xyz[ids[0]]
        u, v, w = directions = [sub(self.xyz[i], origin) for i in ids[1:]]
        cofactors = cross(v, w), cross(w, u), cross(u, v)
        det = dot(u, cofactors[0])
        rhs = [
            dot(d, d) + self.weights[ids[0]] - self.weights[i]
            for d, i in zip(directions, ids[1:])
        ]
        denominator = 2 * det
        numerator = tuple(
            origin[k] * denominator + sum(r * n[k] for r, n in zip(rhs, cofactors))
            for k in range(3)
        )
        if denominator < 0:
            return tuple(-v for v in numerator), -denominator
        return numerator, denominator

    def spatial_regions(self, ids, planes, interior=None):
        """Resolve the entire clipped power partition when projection is unavailable."""
        if interior is None:
            interior = self._build(ids)
        pieces = {p: [] for p in interior.pieces}
        for face in planes:
            for p in self.support(face).pieces:
                pieces[interior.locate_free(p)].append((face, p))
        return 'spatial', list(pieces.items())

    def regions(self, ids, planes):
        """Return the applied rule and (free witness, incident face pieces) pairs."""
        return self.resolve_plan(ids, planes, self.region_plan(ids, planes))

    def region_plan(self, ids, planes):
        """Determine which supports are needed before constructing any of them."""
        numerator, den = self._center_numerators(ids)
        delta = tuple(x - den * c for x, c in zip(numerator, self.xyz[ids[0]]))
        power_num = dot(delta, delta) - self.weights[ids[0]] * den * den
        if power_num <= 0:
            return 'power_bound', None, ()
        visible = {}
        for face, plane in planes.items():
            h = dot(plane[0], numerator) - den * plane[1]
            if h > 0:
                if h * h >= power_num * dot(plane[0], plane[0]):
                    return 'power_bound', None, ()
                visible[face] = (plane, Fraction(h, den))
        # Dry predicates share a positive denominator. Construct the rational
        # center only when the simplex survives both exact bounds.
        q = tuple(Fraction(x, den) for x in numerator)
        # An intruder matters only if its expanded ball can meet the simplex.
        # Each plane rejection is strict, so an exact tangency stays in play.
        intrudes = any(
            not any(
                (h := height(plane, self.xyz[i])) > 0
                and h * h > dot(plane[0], plane[0]) * self.weights[i]
                for plane in planes.values()
            )
            for i in self._lower_power_sites(q, ids[0])
        )
        if intrudes:
            return 'spatial', None, ()
        return ('visible_faces' if visible else 'star'), q, visible

    def resolve_plan(self, ids, planes, plan, interior=None):
        """Connect the certified local regions using the requested supports."""
        rule, q, visible = plan
        if rule == 'power_bound':
            return rule, []
        if rule == 'spatial':
            return self.spatial_regions(ids, planes, interior)
        surfaces = {face: self.support(face) for face in planes}
        ports = [
            (face, p) for face, surface in surfaces.items() for p in surface.pieces
        ]
        if not visible:
            return 'star', [(q, ports)]
        groups = Partition((f, p) for f in visible for p in surfaces[f].pieces)
        for a, b in combinations(visible, 2):
            edge = tuple(sorted(set(a) & set(b)))
            for p in self.support(edge).pieces:
                groups.join(
                    (a, surfaces[a].locate_free(p)), (b, surfaces[b].locate_free(p))
                )
        pieces = {groups.root(g[0]): sorted(g) for g in groups.groups()}
        for f, p in ports:
            if f in visible:
                continue
            t, face = max(
                (Fraction(h, h - height(pl, p)), g) for g, (pl, h) in visible.items()
            )
            piece = surfaces[face].locate(along(q, p, t))
            pieces[groups.root((face, piece))].append((f, p))
        return 'visible_faces', [
            (min(p for _, p in ports), ports) for ports in pieces.values()
        ]
