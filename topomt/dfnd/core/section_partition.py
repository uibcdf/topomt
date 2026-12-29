"""Clip the exact finite free-space skeleton by planar boundaries."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise
from math import gcd, lcm

from ._homogeneous import (
    _cut_faces,
    cartesian,
    clear_between_free_ends,
    homogeneous,
    power_numerator,
)
from .mesh_seams import boundary_faces
from .probe_regions import Partition, ProbeAtlas, _cap, dot, sub
from .region_volume import _facets, _labeled_parts, _partition_integrals, _power_parts


def integer_plane(normal, offset):
    """Encode an oriented rational halfspace in the atlas frame."""
    factor = lcm(offset.denominator, *(v.denominator for v in normal))
    row = tuple(int(v * factor) for v in (*normal, offset))
    divisor = gcd(*row)
    return tuple(v // divisor for v in row[:3]), row[3] // divisor


def plane_value(plane, vertex):
    return dot(plane[0], vertex) - plane[1] * vertex[3]


def solid_clip(faces, plane):
    """Retain the closed clipping of a full-dimensional part."""
    if not faces or all(plane_value(plane, p) >= 0 for face in faces for p in face):
        return ()
    return _cut_faces(faces, plane)


def _clipped_solid(facets, planes):
    """Retain a full-dimensional intersection and its outward facets."""
    rings = [tuple(homogeneous(p) for p in face) for _, face in facets]
    for plane in planes:
        rings = solid_clip(rings, plane)
        if not rings:
            return set(), []
    vertices = {cartesian(p) for face in rings for p in face}
    active = [p for p, _ in facets] + list(planes)
    return vertices, list(_facets(vertices, active))


def _clipped_free_carrier_volume(atlas, ids, cuts):
    """Bound empty volume in the intersection of the carrier and axial cuts."""
    support = atlas._build(ids)
    if not support.pieces:
        return F(0), F(0)
    planes = list(atlas.planes(ids).values())
    if not planes:
        raise ValueError('Clipped occupancy needs a full-dimensional carrier')
    cells = _labeled_parts(atlas, ids, support, planes, {})
    parts = []
    for site, _, facets, _, _ in cells:
        vertices, faces = _clipped_solid(facets, cuts)
        # New corners on the cut can be free even when no original free
        # corner survives. Include each free sector under one volume label.
        labels = {p: 0 for p in vertices if atlas.power(p, site) > 0}
        if labels:
            parts.append((site, vertices, faces, labels, ()))
    if not parts:
        return F(0), F(0)
    bounds, _ = _partition_integrals(atlas, parts, [0])
    lo, hi = bounds[0]
    return max(F(0), lo), hi


class _CarrierPartition:
    """Clip a checked carrier and recover original wet IDs at new vertices."""

    def __init__(self, atlas, ids, graph, members):
        self.atlas = atlas
        self.support = atlas._build(ids)
        self.powers = list(
            _power_parts(atlas, ids, graph, members, support=self.support)
        )
        self.owners = {
            self.support.locate(
                tuple(F(v) * atlas.scale for v in graph['nodes'][rid]['witness_nm'])
            ): rid
            for rid in members
        }

    def clipped(self, planes, *, side=None, first=0):
        """Optionally refine each original ID by its connected section part."""
        for site, _, facets, _, _ in self.powers:
            vertices, faces = _clipped_solid(facets, planes)
            if not vertices:
                continue
            labels = {}
            for p in vertices:
                if self.atlas.power(p, site) > 0:
                    rid = self.owners[self.support.locate_free(p)]
                    labels[p] = (
                        rid if side is None else (rid, side.locate(p, site) + first)
                    )
            yield site, vertices, faces, labels, []


def opposite(plane):
    """Reverse the orientation of a halfspace."""
    return tuple(-v for v in plane[0]), -plane[1]


def face_polygon(faces, plane):
    """Recover the polygon on one active plane of a clipped hull."""
    return _cap(
        {cartesian(p) for f in faces for p in f if plane_value(plane, p) == 0},
        plane[0],
    )


def _plane_polygon(facets, plane):
    negative = solid_clip(facets, plane)
    if not negative or not solid_clip(facets, opposite(plane)):
        raise ValueError(
            'Section plane must pass through the interior of the center hull'
        )
    return face_polygon(negative, plane)


def _hull(network, atlas):
    incidence = defaultdict(list)
    for row in network.tetra_atoms:
        ids = tuple(sorted(map(int, row)))
        for face, plane in atlas.planes(ids).items():
            incidence[face].append(plane)
    hull, _ = boundary_faces(atlas, incidence)
    coplanar: dict[tuple, set[tuple]] = defaultdict(set)
    for face in hull:
        n, b = incidence[face][0]
        coplanar[integer_plane(n, b)].update(atlas.xyz[i] for i in face)
    if not coplanar:
        raise ValueError('Section partition requires a full-dimensional center hull')
    facets = [
        tuple(homogeneous(p) for p in _cap(vertices, n))
        for (n, _), vertices in coplanar.items()
    ]
    return tuple(coplanar), facets


def _cells(atlas, hull, *, sites=None):
    """Build only requested cells, always clipping against every obstacle."""
    for i in atlas.sites if sites is None else sites:
        center = atlas.xyz[i]
        adjacent = sorted(
            (j for j in atlas.sites if j != i),
            key=lambda j: dot(sub(atlas.xyz[j], center), sub(atlas.xyz[j], center)),
        )
        faces = hull
        for j in adjacent:
            faces = solid_clip(faces, atlas.bisector(i, j))
            if not faces:
                break
        if faces and any(
            power_numerator(p, center, atlas.weights[i]) > 0 for f in faces for p in f
        ):
            yield i, faces


class _Side:
    def __init__(self, atlas, cells):
        self.atlas = atlas
        groups = Partition()
        values: dict[tuple, int] = {}
        self.cells = {}
        for i, faces in cells:
            vertices = set(p for face in faces for p in face)
            self.cells[i] = vertices
            center = atlas.xyz[i]
            for p in vertices - values.keys():
                q = values[p] = power_numerator(p, center, atlas.weights[i])
                if q > 0:
                    groups.parent[p] = p
            for face in faces:
                for a, b in pairwise(face + face[:1]):
                    if (
                        values[a] > 0
                        and values[b] > 0
                        and groups.root(a) != groups.root(b)
                        and clear_between_free_ends(a, b, center, values[a])
                    ):
                        groups.join(a, b)
        self.groups = sorted((sorted(p) for p in groups.groups()), key=lambda g: g[0])
        self.labels = {p: i for i, group in enumerate(self.groups) for p in group}

    def locate(self, point, site=None):
        """Locate a strictly free point known to be on this closed side."""
        h = homogeneous(point)
        if h in self.labels:
            return self.labels[h]
        if site not in self.cells:
            site = min(self.cells, key=lambda i: (self.atlas.power(point, i), i))
        radial = sub(point, self.atlas.xyz[site])
        vertex = max(self.cells[site], key=lambda p: F(dot(radial, p), p[3]))
        if vertex not in self.labels:
            raise ArithmeticError('Free point has no incident clipped component')
        return self.labels[vertex]


class SectionAtlas:
    """Reuse a finite atom-center hull and its exact power cells for cuts."""

    def __init__(self, network, probe):
        self.atlas = atlas = ProbeAtlas(network.atom_coords, network.atom_radii, probe)
        self.hull_planes, self.facets = _hull(network, atlas)
        self.cells = dict(_cells(atlas, self.facets))

    def cut(self, point, normal):
        atlas = self.atlas
        plane = integer_plane(normal, dot(normal, point))
        reverse = opposite(plane)
        section = self.plane_support(plane)
        sides = []
        for halfspace in (plane, reverse):
            cells = (
                (i, region)
                for i, faces in self.cells.items()
                if (region := solid_clip(faces, halfspace))
            )
            sides.append(_Side(atlas, cells))
        return (plane, reverse), sides, section

    def plane_support(self, plane):
        """Find global planar pieces before any other plane clips them."""
        return self.atlas.polygon(self.plane_polygon(plane))

    def plane_polygon(self, plane):
        """Return the exact finite hull section on an interior plane."""
        return _plane_polygon(self.facets, plane)

    def arrangement(self, planes):
        """Split only surviving sectors and retain each finite free skeleton."""
        sectors: dict[tuple[int, ...], tuple] = {(): (self.facets, self.cells)}
        for plane in planes:
            divided = {}
            for signs, (hull, cells) in sectors.items():
                for sign, cut in ((-1, plane), (1, opposite(plane))):
                    facets = solid_clip(hull, cut)
                    if not facets:
                        continue
                    split = {
                        i: part
                        for i, rings in cells.items()
                        if (part := solid_clip(rings, cut))
                    }
                    if split:
                        divided[(*signs, sign)] = facets, split
            sectors = divided
        result = {}
        for signs, (facets, cells) in sectors.items():
            side = _Side(self.atlas, cells.items())
            if side.groups:
                result[signs] = facets, side
        return result
