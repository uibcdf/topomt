"""Exact integer coordinates for clipping planar and spatial power cells."""

from fractions import Fraction
from functools import cmp_to_key
from itertools import combinations
from math import gcd, lcm


def homogeneous(point):
    """Encode a Cartesian point with a common positive denominator."""
    if all(isinstance(x, int) for x in point):
        return (*point, 1)
    den = lcm(*(x.denominator for x in point))
    return tuple(x.numerator * (den // x.denominator) for x in point) + (den,)


def cartesian(point):
    """Recover Cartesian coordinates from a homogeneous point."""
    x, y, z, den = point
    return (x, y, z) if den == 1 else tuple(Fraction(n, den) for n in (x, y, z))


def power_numerator(p, center, weight):
    """Return the point's signed power times its squared denominator."""
    x, y, z, den = p
    dx, dy, dz = x - den * center[0], y - den * center[1], z - den * center[2]
    return dx * dx + dy * dy + dz * dz - weight * den * den


def clear_between_free_ends(a, b, center, power_a):
    """Test the minimum power on a segment whose two endpoints are strictly free."""
    ad, bd = a[3], b[3]
    dx, dy, dz = (b[k] * ad - a[k] * bd for k in range(3))
    toward = (
        (ad * center[0] - a[0]) * dx
        + (ad * center[1] - a[1]) * dy
        + (ad * center[2] - a[2]) * dz
    )
    if toward <= 0:
        return True
    length2 = dx * dx + dy * dy + dz * dz
    # The projection parameter is toward * bd / length2. If it is inside
    # the edge, the minimum power has the sign of power_a * length2 - toward².
    return toward * bd >= length2 or power_a * length2 > toward * toward


def _intersection(a, b, u, v):
    # u*B - v*A lies on the plane and on AB for either orientation.
    point = tuple(u * y - v * x for x, y in zip(a, b, strict=True))
    divisor = gcd(*point)
    if point[3] < 0:
        divisor = -divisor
    return tuple(x // divisor for x in point)


def _cut(polygon, plane):
    (nx, ny, nz), offset = plane
    heights = [nx * x + ny * y + nz * z - offset * w for x, y, z, w in polygon]
    if max(heights) <= 0:
        return polygon
    if min(heights) > 0:
        return ()
    clipped = []
    a, u = polygon[-1], heights[-1]
    for b, v in zip(polygon, heights, strict=True):
        if u < 0 < v or v < 0 < u:
            clipped.append(_intersection(a, b, u, v))
        if v <= 0:
            clipped.append(b)
        a, u = b, v
    return tuple(dict.fromkeys(clipped))


def planar_skeletons(corners, cuts):
    """Yield Cartesian vertices and boundary edges for each closed clipped cell."""
    polygon = tuple(homogeneous(p) for p in corners)
    decoded = dict(zip(polygon, corners, strict=True))
    for planes in cuts:
        cell = polygon
        for plane in planes:
            cell = _cut(cell, plane)
            if not cell:
                break
        for p in cell:
            if p not in decoded:
                decoded[p] = cartesian(p)
        boundary = tuple(decoded[p] for p in cell)
        edges = zip(boundary[-1:] + boundary[:-1], boundary)
        yield (
            tuple(sorted(set(boundary))),
            {(min(a, b), max(a, b)) for a, b in edges if a != b},
        )


def _section_hull(points, normal):
    if len(points) <= 2:
        return tuple(points)
    omit = max(range(3), key=lambda d: abs(normal[d]))
    i, j = (d for d in range(3) if d != omit)

    def compare(a, b):
        return (a[i] * b[3] - b[i] * a[3]) or (a[j] * b[3] - b[j] * a[3])

    ordered = sorted(points, key=cmp_to_key(compare))

    def half(chain):
        hull = []
        for c in chain:
            while len(hull) >= 2:
                a, b = hull[-2:]
                # Positive denominators cancel from the projected orientation.
                dx = b[i] * a[3] - a[i] * b[3]
                dy = b[j] * a[3] - a[j] * b[3]
                if dx * (c[j] * a[3] - a[j] * c[3]) > dy * (c[i] * a[3] - a[i] * c[3]):
                    break
                hull.pop()
            hull.append(c)
        return hull[:-1]

    return tuple(half(ordered) + half(reversed(ordered)))


def _cut_faces(faces, plane):
    (nx, ny, nz), offset = plane
    heights = {
        p: nx * p[0] + ny * p[1] + nz * p[2] - offset * p[3]
        for p in {p for face in faces for p in face}
    }
    if max(heights.values()) <= 0:
        return faces
    if min(heights.values()) > 0:
        return ()
    retained, crossings, section = [], {}, set()
    for face in faces:
        ring = []
        a = face[-1]
        u = heights[a]
        for b in face:
            v = heights[b]
            if u < 0 < v or v < 0 < u:
                # Opposite facet orientations describe the same crossed edge.
                edge = (a, b) if a < b else (b, a)
                if edge not in crossings:
                    crossings[edge] = _intersection(a, b, u, v)
                    section.add(crossings[edge])
                ring.append(crossings[edge])
            if v <= 0:
                ring.append(b)
                if v == 0:
                    section.add(b)
            a, u = b, v
        if ring:
            retained.append(tuple(dict.fromkeys(ring)))
    if section:
        retained.append(_section_hull(section, plane[0]))
    return retained


def spatial_skeletons(corners, cuts):
    """Yield closed cells, decoding only points that survive every halfspace."""
    vertices = tuple(homogeneous(p) for p in corners)
    domain = tuple(combinations(vertices, 3))
    decoded = dict(zip(vertices, corners, strict=True))
    for planes in cuts:
        faces = domain
        for plane in planes:
            faces = _cut_faces(faces, plane)
            if not faces:
                break
        # Shared owner vertices have the same primitive integer representation.
        points = {p for f in faces for p in f}
        for p in points:
            if p not in decoded:
                decoded[p] = cartesian(p)
        # Ordered Cartesian indices give every undirected edge one orientation.
        ordered = sorted(points, key=decoded.__getitem__)
        rank = {p: i for i, p in enumerate(ordered)}
        edges = set()
        for face in faces:
            a = rank[face[-1]]
            for p in face:
                b = rank[p]
                if a != b:
                    edges.add((a, b) if a < b else (b, a))
                a = b
        cell = tuple(decoded[p] for p in ordered)
        yield cell, {(cell[a], cell[b]) for a, b in edges}
