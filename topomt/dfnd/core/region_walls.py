"""Bound expanded-sphere wall areas by local wet region and atomic site."""

from fractions import Fraction as F
from math import ceil, floor

from .probe_regions import dot, height, sub
from .region_volume import _SCALE, _atan_root, _edge_flux, _power_parts, _root


def _wall_primitive(q, a, h2, d, radius):
    """Combine the planar and volume fluxes before rounding the area in nm²."""
    if not q:
        return F(0), F(0)
    ratio = q / (a * d)
    angle = _atan_root(ratio)
    radial = _atan_root(ratio * h2 / (h2 + d + q / a))
    # (h * planar area - 3 * volume) / radius cancels the linear term.
    lo, hi = _root(h2) if h2 < radius**2 else (radius, radius)
    lower = radius * (lo * angle[0] - radius * radial[1])
    upper = radius * (hi * angle[1] - radius * radial[0])
    return F(floor(lower * _SCALE), _SCALE), F(ceil(upper * _SCALE), _SCALE)


def _cuts_ball(atlas, i, vertices, facets):
    """Does a full-dimensional power cell contain a strictly blocked point?"""
    return _cuts_sphere(atlas.xyz[i], atlas.weights[i], vertices, facets)


def _cuts_sphere(center, weight, vertices, facets):
    """Test positive volume against a sphere in the same coordinate frame."""

    def power(p):
        d = sub(p, center)
        return dot(d, d) - weight

    if any(power(p) < 0 for p in vertices):
        return True
    # If the center is outside, the nearest point is on a face, edge or
    # vertex. Strict comparisons exclude point tangencies without a tolerance.
    outside = []
    for plane, _ in facets:
        h = height(plane, center)
        if h <= 0:
            continue
        normal = plane[0]
        n2 = dot(normal, normal)
        if h * h >= weight * n2:
            return False
        outside.append((normal, F(h, n2)))
    if not outside:
        return True
    for normal, t in outside:
        foot = tuple(x - t * n for x, n in zip(center, normal, strict=True))
        if all(height(plane, foot) <= 0 for plane, _ in facets):
            return True
    for _, cycle in facets:
        for p, q in zip(cycle, cycle[1:] + cycle[:1], strict=True):
            edge = sub(q, p)
            toward = dot(sub(center, p), edge)
            length2 = dot(edge, edge)
            if 0 < toward < length2 and power(p) * length2 < toward**2:
                return True
    return False


def _cell_walls(atlas, ids, graph, members):
    """Return sparse wall intervals per local region and internal site index."""
    return _partition_walls(atlas, _power_parts(atlas, ids, graph, members), members)


def _partition_walls(atlas, parts, members):
    """Integrate the partition also used to classify limiting contacts."""
    walls: dict[int, dict[int, tuple[F, F]]] = {rid: {} for rid in members}
    for i, vertices, facets, labels, _ in parts:
        owners = {labels[p] for p in vertices if p in labels}
        if not owners or not _cuts_ball(atlas, i, vertices, facets):
            continue
        # Each free vertex sees a positive patch along segments to a
        # neighborhood of an interior blocked point in this convex cell.
        bounds = {rid: (F(0), F(0)) for rid in owners}
        center = atlas.xyz[i]
        radius = F(atlas.radii[i], atlas.scale)
        shifted = {
            p: tuple(F(x, atlas.scale) for x in sub(p, center)) for p in vertices
        }
        for plane, cycle in facets:
            for a, b in zip(cycle, cycle[1:] + cycle[:1], strict=True):
                if a not in labels and b not in labels:
                    continue
                for end, lo, hi in _edge_flux(
                    shifted[a], shifted[b], plane[0], radius, primitive=_wall_primitive
                ):
                    rid = labels[(a, b)[end]]
                    lower, upper = bounds[rid]
                    bounds[rid] = lower + lo, upper + hi
        for rid, (lo, hi) in bounds.items():
            if hi <= 0:
                raise ArithmeticError('Nonpositive upper area for an exposed sphere')
            walls[rid][i] = max(F(0), lo), hi
    return walls
