"""Exact common subdivisions across coplanar, differently triangulated faces."""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd

from .probe_regions import _clip, cross, dot, height, sub


def _area(polygon, axes):
    """Twice the unsigned area on a common coordinate plane."""
    i, j = axes
    return abs(
        sum(
            a[i] * b[j] - a[j] * b[i]
            for a, b in zip(polygon, polygon[1:] + polygon[:1])
        )
    )


def _intersection(polygon, triangle, normal):
    for k, a in enumerate(triangle):
        b = triangle[(k + 1) % 3]
        n = cross(sub(b, a), normal)
        if dot(n, sub(triangle[k - 1], a)) > 0:
            n = tuple(-x for x in n)
        clipped = _clip((polygon,), (n, dot(n, a)), False)
        if not clipped:
            return ()
        polygon = clipped[0]
    return polygon


def _subdivide(atlas, normal, faces):
    """Certify coverage and disjoint interiors on each side of a planar seam."""
    omit = max(range(3), key=lambda k: abs(normal[k]))
    axes = tuple(i for i in range(3) if i != omit)
    triangles = {f: tuple(atlas.xyz[v] for v in f) for f in faces}
    bounds = {
        f: tuple((min(p[i] for p in tri), max(p[i] for p in tri)) for i in axes)
        for f, tri in triangles.items()
    }
    covered: Counter[tuple] = Counter()
    overlaps = []
    for a, b in combinations(faces, 2):
        if any(
            hi <= lo2 or hi2 <= lo for (lo, hi), (lo2, hi2) in zip(bounds[a], bounds[b])
        ):
            continue
        polygon = _intersection(triangles[a], triangles[b], normal)
        area = _area(polygon, axes)
        if not area:
            continue
        if faces[a] == faces[b]:
            raise ValueError(
                f'Strict DFND requires a conforming solid mesh. Overlapping interiors at {a}, {b}.'
            )
        covered[a] += area
        covered[b] += area
        overlaps.append((a, b, polygon))
    for face, triangle in triangles.items():
        if covered[face] != _area(triangle, axes):
            raise ValueError(
                f'Strict DFND requires a conforming solid mesh. Unmatched face {face}.'
            )
    return overlaps


def boundary_faces(atlas, incidence):
    """Separate exterior faces from verified internal planar tilings."""
    hull = []
    groups: defaultdict[tuple, dict[tuple, bool]] = defaultdict(dict)
    for face, planes in incidence.items():
        plane = planes[0]
        if len(planes) == 2 and dot(plane[0], planes[1][0]) < 0:
            continue
        if len(planes) != 1:
            raise ValueError(
                f'Strict DFND requires a conforming solid mesh. Folded face {face}.'
            )
        if all(height(plane, x) <= 0 for x in atlas.xyz):
            hull.append(face)
            continue
        coeffs = (*plane[0], plane[1])
        divisor = gcd(*coeffs)
        oriented = tuple(c // divisor for c in coeffs)
        key = min(oriented, tuple(-c for c in oriented))
        groups[key][face] = oriented == key
    overlaps = []
    for plane, faces in groups.items():
        overlaps.extend(_subdivide(atlas, plane[:3], faces))
    return hull, overlaps


def _check_single_cover(atlas, solid_cells):
    """Require multiplicity one after matching faces with boundary_faces.

    Across every internal face the entering and leaving sheets balance,
    including on subdivided seams. All remaining faces support the convex
    hull. Hence a generic segment in its interior has constant coverage
    away from faces. A point strictly inside one tetrahedron and outside
    every other closed cell certifies that this constant is one.
    """
    cells = iter(solid_cells)
    first = next(cells, None)
    if first is None or not atlas.planes(first):
        raise ValueError('Expected a solid DFND mesh')
    # Four times the centroid avoids rounding, even for thin cells.
    witness = tuple(map(sum, zip(*(atlas.xyz[i] for i in first))))
    for ids in cells:
        if all(
            dot(n, witness) <= 4 * offset for n, offset in atlas.planes(ids).values()
        ):
            raise ValueError('DFND mesh interiors overlap')
