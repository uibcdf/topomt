"""Exact integer coordinates for clipping a segment or convex planar polygon."""

from fractions import Fraction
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
            # u*B - v*A lies on the plane and on AB for either orientation.
            point = tuple(u * y - v * x for x, y in zip(a, b, strict=True))
            divisor = gcd(*point)
            if point[3] < 0:
                divisor = -divisor
            clipped.append(tuple(x // divisor for x in point))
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
