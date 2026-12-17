"""Outward center-volume bounds from the free edges of clipped power cells.

Work in nm on the exact received model. A spherical boundary has zero
radial flux. On each planar facet the corresponding planar flux vanishes
on the circle as well, so only free edge intervals need region labels.
"""

from fractions import Fraction as F
from math import ceil, floor, isqrt

from .probe_regions import _cap, cross, dot, height, sub

_SCALE = 1 << 192


def _root(value):
    """Bound a nonnegative rational square root on the binary grid."""
    lower = isqrt((value.numerator * _SCALE**2) // value.denominator)
    return F(lower, _SCALE), F(lower + 1, _SCALE)


def _atan_root(value):
    """Enclose atan(sqrt(value)) using monotone half angles and a signed tail."""
    if not value:
        return F(0), F(0)
    scale = _SCALE
    lo = isqrt((value.numerator * scale**2) // value.denominator)
    hi = lo + 1
    # Four halvings put even an unbounded positive argument below tan(pi/32).
    for _ in range(4):
        lo = lo * scale // (scale + isqrt(scale**2 + lo**2) + 1)
        hi = -(-hi * scale // (scale + isqrt(scale**2 + hi**2)))
    low_power, high_power = lo, hi
    lower = upper = 0
    k = 1
    while high_power > 1:
        if k % 4 == 1:
            lower += low_power // k
            upper -= -high_power // k
        else:
            lower += -high_power // k
            upper -= low_power // k
        low_power = low_power * lo**2 // scale**2
        high_power = -(-high_power * hi**2 // scale**2)
        k += 2
    # The first omitted power bounds the entire alternating tail. Keep
    # both factors nonnegative for the interval product in _primitive.
    return F(16 * max(0, lower - 1), scale), F(16 * (upper + 1), scale)


def _primitive(q, a, h2, d, radius):
    """Enclose the oriented edge primitive in magnitude coordinates q = v².

    The sign of the normal factor and the sign of v are handled by the
    caller. All arguments of roots are rational, including at sphere cuts.
    """
    if q == 0:
        return F(0), F(0)
    first = _root(q * h2 * d / a)
    ratio = q / (a * d)
    angle = _atan_root(ratio)
    radial = _atan_root(ratio * h2 / (h2 + d + q / a))
    cube = radius**3
    if h2 <= radius**2:
        factor = (3 * radius**2 - h2) / 2
        lo, hi = _root(h2)
        weight = lo * factor, hi * factor
    else:
        weight = cube, cube
    lower = first[0] / 2 - weight[1] * angle[1] + cube * radial[0]
    upper = first[1] / 2 - weight[0] * angle[0] + cube * radial[1]
    return F(floor(lower * _SCALE / 3), _SCALE), F(ceil(upper * _SCALE / 3), _SCALE)


def _edge_flux(left, right, normal, radius):
    """Yield signed flux bounds by free endpoint, including tangential splits."""
    edge = sub(right, left)
    alpha = dot(left, normal)
    orientation = dot(left, cross(edge, normal))
    if not alpha or not orientation:
        return
    n2 = dot(normal, normal)
    a = dot(edge, edge)
    b = dot(left, edge)
    h2 = alpha**2 / n2
    d = orientation**2 / (a * n2)
    cut = max(F(0), a * (radius**2 - h2 - d))
    origin = _primitive(cut, a, h2, d, radius)
    for endpoint, v, sign in ((0, b, -1), (1, b + a, 1)):
        if v * v <= cut:
            continue
        # Subtract the primitive at the nearest cut on the same side of
        # v=0. Terms from a common cut cancel when both ends lie beyond it.
        lower, upper = _primitive(v * v, a, h2, d, radius)
        lo, hi = lower - origin[1], upper - origin[0]
        if sign * v * alpha * orientation < 0:
            lo, hi = -hi, -lo
        yield endpoint, lo, hi


def _facets(vertices, planes):
    """Recover outward cycles from exact carrier and owner halfspaces."""
    seen = set()
    for plane in planes:
        face = frozenset(p for p in vertices if height(plane, p) == 0)
        if len(face) < 3 or face in seen:
            continue
        seen.add(face)
        normal = plane[0]
        cycle = _cap(face, normal)
        if len(cycle) < 3:
            continue
        p, q, r = cycle[:3]
        if dot(cross(sub(q, p), sub(r, p)), normal) < 0:
            cycle = cycle[::-1]
        yield normal, cycle


def _local_owners(atlas, support, planes, graph, members):
    """Bind independent power pieces to the original strict witnesses."""
    owners = {}
    for rid in members:
        node = graph['nodes'][rid]
        point = tuple(F(x) * atlas.scale for x in node['witness_nm'])
        if any(height(plane, point) > 0 for plane in planes):
            raise ValueError('DFND witness is outside its carrier')
        owner = support.locate(point)
        if owner in owners:
            raise ValueError('Two DFND witnesses name the same local region')
        for pid in node['patch_ids']:
            patch = graph['patches'][pid]
            end = tuple(F(x) * atlas.scale for x in patch['witness_nm'])
            if max(height(plane, end) for plane in planes) != 0:
                raise ValueError('DFND passage is outside the carrier boundary')
            if support.locate(end) != owner:
                raise ValueError('DFND witness and incident passage disagree')
        owners[owner] = rid
    if set(owners) != set(support.pieces):
        raise ValueError('Incomplete DFND witness coverage')
    return owners


def _cell_volumes(atlas, ids, graph, members):
    """Integrate all siblings together, retaining disjoint contributions in nm³."""
    planes = list(atlas.planes(ids).values())
    if not planes:
        raise ValueError('A flat carrier cannot contain a wet region')
    support = atlas._build(ids)
    owners = _local_owners(atlas, support, planes, graph, members)
    bounds = {rid: (F(0), F(0)) for rid in members}
    partition = F(0)
    for i, vertices in support.cells.items():
        if len(vertices) < 4:
            continue
        cuts = planes + [atlas.bisector(i, j) for j in support.cells if j != i]
        # Ignore cells lying entirely on an active constraint.
        if any(all(height(plane, p) == 0 for p in vertices) for plane in cuts):
            continue
        center = atlas.xyz[i]
        radius = F(atlas.radii[i], atlas.scale)
        shifted = {
            p: tuple(F(x, atlas.scale) for x in sub(p, center)) for p in vertices
        }
        for normal, cycle in _facets(vertices, cuts):
            # Accumulate six times the signed cell volume in lattice units.
            for j in range(1, len(cycle) - 1):
                partition += dot(cycle[0], cross(cycle[j], cycle[j + 1]))
            for a, b in zip(cycle, cycle[1:] + cycle[:1]):
                if a not in support.labels and b not in support.labels:
                    continue
                for endpoint, lo, hi in _edge_flux(
                    shifted[a], shifted[b], normal, radius
                ):
                    rid = owners[support.labels[(a, b)[endpoint]]]
                    lower, upper = bounds[rid]
                    bounds[rid] = lower + lo, upper + hi
    p, q, r, s = (atlas.xyz[i] for i in ids)
    determinant = abs(dot(sub(q, p), cross(sub(r, p), sub(s, p))))
    if partition != determinant:
        raise ArithmeticError('Power cells do not partition the original tetrahedron')
    if any(hi <= 0 for lo, hi in bounds.values()):
        raise ArithmeticError('Nonpositive upper bound for a strict wet region')
    return bounds
