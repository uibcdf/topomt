"""Connected center-space sections on rational planes in a closed convex hull."""

from dataclasses import dataclass
from fractions import Fraction as F

from devtools.benchlab import crossing_area as area
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import (
    _exact,
    _Interval,
    _outward,
    _pi,
    _sqrt,
)
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
)
from devtools.reference_validator.verify.polytope import _integer_coordinates
from devtools.reference_validator.verify.power_cells import _geometric_edges
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import ProbeAtlas, _cap, cross, dot, sub

BITS = 192
ZERO = _exact(0)
PAIRS = ((0, 0), (1, 1), (0, 1))


def _root(q):
    if q.upper < 0:
        raise ArithmeticError('Negative squared measurement')
    return _Interval(_sqrt(max(F(0), q.lower), BITS).lower, _sqrt(q.upper, BITS).upper)


def _basis(n):
    k = min(range(3), key=lambda i: abs(n[i]))
    u = cross(n, tuple(int(i == k) for i in range(3)))
    v = cross(n, u)
    # Exact perpendiculars of moderate magnitude. Normalize the moments later.
    return tuple(point([x / max(map(abs, w)) for x in w]) for w in (u, v))


def _weighted_edge(y, e, r2):
    """Integrate q and t*q where q=|y+t*e|²-r² is positive on the edge."""
    a, b, c = dot(e, e), dot(y, e), dot(y, y) - r2
    s = t = ZERO
    for start, end in area._outside(b, b + a, b * b - a * c):
        lo, hi = (_outward((p - _exact(b)) / _exact(a), BITS) for p in (start, end))
        x = z = _exact(1)
        powers = []
        for k in range(1, 5):
            x, z = x * lo, z * hi
            powers.append((z - x) / _exact(k))
        s += _exact(c) * powers[0] + _exact(2 * b) * powers[1] + _exact(a) * powers[2]
        t += _exact(c) * powers[1] + _exact(2 * b) * powers[2] + _exact(a) * powers[3]
    return _outward(s, BITS), _outward(t, BITS)


def _moments(tri, site, weight, origin, axes):
    """Integrate 1, u, v, u², v², uv in the free part of one owned triangle."""
    value = area._triangle(tri, site, weight)
    if not value.upper:
        return [ZERO] * 6
    a, b, c = tri
    n = cross(sub(b, a), sub(c, a))
    n2 = dot(n, n)
    scale = _sqrt(n2, BITS)
    h = dot(sub(site, a), n) / n2
    center = point([x - h * y for x, y in zip(site, n)])
    r2 = max(F(0), weight - h * h * n2)
    # The polynomial fluxes vanish on the circle. Only the free portions
    # of straight edges contribute. The mixed moments use a symmetric field.
    first = [ZERO, ZERO]
    second = [ZERO] * 3
    correction = ZERO
    for p, q in ((a, b), (b, c), (c, a)):
        y, e = sub(p, center), sub(q, p)
        s, t = _weighted_edge(y, e, r2)
        outward = cross(e, n)
        normal = [_exact(dot(w, outward)) / scale for w in axes]
        offsets = [_exact(dot(y, w)) * s + _exact(dot(e, w)) * t for w in axes]
        for i in range(2):
            first[i] += s * normal[i] / _exact(2)
        for k, (i, j) in enumerate(PAIRS):
            second[k] += (offsets[i] * normal[j] + offsets[j] * normal[i]) / _exact(4)
        correction += s * _exact(dot(y, outward)) / scale / _exact(8)
    correction -= value * _exact(r2 / 4)
    # Shift from the projected atom center to the station.
    d = [_exact(dot(sub(center, origin), w)) for w in axes]
    for k, (i, j) in enumerate(PAIRS):
        second[k] += (
            d[i] * first[j]
            + d[j] * first[i]
            + d[i] * d[j] * value
            - _exact(dot(axes[i], axes[j])) * correction
        )
    return [
        _outward(x, BITS)
        for x in (value, first[0] + d[0] * value, first[1] + d[1] * value, *second)
    ]


@dataclass(frozen=True)
class Patch:
    """Planar area, centroid and covariance-equivalent ellipse diameters in nm units."""

    witness: tuple
    area: _Interval
    centroid: tuple
    centroid_state: str
    equivalent: _Interval
    widths: tuple


class Cut:
    """One entire plane section with its original station and local patch IDs."""

    def __init__(self, model, atlas, p, n, polygon):
        self.model = model
        self.atlas = atlas
        self.p, self.n = p, n
        self.axes = _basis(n)
        self.polygon = polygon
        self.support, triangles = area._partition(
            atlas, tuple(self._scaled(x) for x in polygon)
        )
        totals = {key: [ZERO] * 6 for key in self.support.pieces}
        for key, tri, i in triangles:
            atom = model.atoms[i]
            local = tuple(self._nm(x) for x in tri)
            raw = _moments(
                local, atom.center, (atom.radius + model.probe) ** 2, p, self.axes
            )
            totals[key] = [x + y for x, y in zip(totals[key], raw, strict=True)]
        self.parts = [
            self._describe(i, self._nm(key), totals[key])
            for i, key in enumerate(self.support.pieces)
        ]
        self.selected = self.locate(p)
        self.disk = self._disk() if self.selected is not None else None

    def _scaled(self, p):
        return tuple(x * self.atlas.scale for x in p)

    def _nm(self, p):
        return point([F(x, self.atlas.scale) for x in p])

    def locate(self, p: tuple) -> int | None:
        """Return a patch index, or None for a blocked point in this section."""
        if dot(self.n, sub(p, self.p)) or not contains(self.model.domain, p):
            raise ValueError('Point outside section')
        if not point_is_free(self.model, p):
            return None
        return self.support.pieces.index(self.support.locate_free(self._scaled(p)))

    def _disk(self):
        # Boundary of the hull polygon remains relevant even on an end face.
        edges = zip(self.polygon, self.polygon[1:] + self.polygon[:1])
        distances = [
            _sqrt(_squared(self.p, _closest(self.p, a, b)), BITS) for a, b in edges
        ]
        for atom in self.model.atoms:
            h2 = dot(sub(atom.center, self.p), self.n) ** 2 / dot(self.n, self.n)
            r2 = (atom.radius + self.model.probe) ** 2 - h2
            if r2 >= 0:
                distances.append(
                    _sqrt(_squared(atom.center, self.p) - h2, BITS) - _sqrt(r2, BITS)
                )
        return _Interval(
            min(d.lower for d in distances), min(d.upper for d in distances)
        )

    def _centroid_state(self, index, coefficients, xyz):
        margins = []
        for a in self.model.atoms:
            d = sum(((x - _exact(y)).square() for x, y in zip(xyz, a.center)), ZERO)
            margins.append(d - _exact((a.radius + self.model.probe) ** 2))
        if any(q.upper <= 0 for q in margins):
            return 'blocked'
        if any(q.lower <= 0 for q in margins):
            return 'unresolved'
        # The true centroid lies in the convex hull. Join it to a rational
        # point in the same free interval box on the exact section plane.
        mid = [(v.lower + v.upper) / 2 for v in coefficients]
        test = point(
            [
                x + sum(w[k] * s for w, s in zip(self.axes, mid))
                for k, x in enumerate(self.p)
            ]
        )
        if not contains(self.model.domain, test):
            return 'unresolved'
        return 'inside' if self.locate(test) == index else 'other_patch'

    def _describe(self, index, witness, raw):
        a, u, v, uu, vv, uv = raw
        if a.lower <= 0:
            raise ArithmeticError('Unresolved positive section area')
        norms = [_exact(dot(w, w)) for w in self.axes]
        coeff = [x / a / s for x, s in zip((u, v), norms)]
        xyz = tuple(
            _outward(
                _exact(x)
                + sum((_exact(w[k]) * t for w, t in zip(self.axes, coeff)), ZERO),
                BITS,
            )
            for k, x in enumerate(self.p)
        )
        xx = (uu / a - (u / a).square()) / norms[0]
        yy = (vv / a - (v / a).square()) / norms[1]
        xy2 = (uv / a - u * v / a.square()).square() / (norms[0] * norms[1])
        gap = _root((xx - yy).square() + _exact(4) * xy2)
        widths = tuple(
            _exact(4) * _root(value / _exact(2))
            for value in (xx + yy - gap, xx + yy + gap)
        )
        return Patch(
            witness,
            a,
            xyz,
            self._centroid_state(index, coeff, xyz),
            _root(a / _pi(52)),
            widths,
        )


class Sections:
    """Reuse the exact convex hull edges and probe model across planes."""

    def __init__(self, model: Model):
        self.model = model
        self.atlas = ProbeAtlas(
            [a.center for a in model.atoms],
            [a.radius for a in model.atoms],
            model.probe,
        )
        self.vertices = model.domain.vertices
        self.edges = _geometric_edges(
            [_integer_coordinates(p) for p in self.vertices], domain_planes(model)
        )

    @attributed('geometry', route='benchlab', retain=False)
    def cut(self, station: tuple, normal: tuple) -> Cut:
        """Intersect the entire hull with the specified plane through a station."""
        p, n = point(station), point(normal)
        if not any(n) or not contains(self.model.domain, p):
            raise ValueError('Expected a nonzero normal and a station in the hull')
        heights = [dot(n, sub(x, p)) for x in self.vertices]
        corners = {x for x, h in zip(self.vertices, heights) if not h}
        for i, j in self.edges:
            a, b = heights[i], heights[j]
            if a * b < 0:
                corners.add(
                    point(
                        [
                            (a * y - b * x) / (a - b)
                            for x, y in zip(self.vertices[i], self.vertices[j])
                        ]
                    )
                )
        polygon = _cap(corners, n)
        if len(polygon) < 3:
            raise ValueError('Degenerate hull section')
        return Cut(self.model, self.atlas, p, n, polygon)
