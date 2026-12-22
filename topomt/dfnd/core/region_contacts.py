"""Exact limiting contacts on a wet region's clipped power cells."""

from fractions import Fraction as F

from .beach import _mean, _nearest
from .probe_regions import _cap, _clip, along, dot, height, sub
from .region_volume import _root


def _section(atlas, i, vertices, dimension, nearest):
    """Intersect a convex set with the site sphere, keeping one defining chord."""

    def power(p):
        return atlas.power(p, i)

    high = max(vertices, key=power)
    hi = power(high)
    if hi < 0:
        return None
    if hi == 0:
        return 0, high, None
    low = min(vertices, key=power)
    if power(low) >= 0:
        low = nearest()
    lo = power(low)
    if lo > 0:
        return None
    if lo == 0:
        return 0, low, None
    # Convexity bounds the power of the mean by hi. Move the blocked
    # endpoint into the relative interior so the crossing has full rank.
    inner = along(low, _mean(vertices), -F(lo, 2 * (hi - lo)))
    return dimension - 1, high, inner


def _tied_section(atlas, i, normal, polygon, v):
    """Clip a tied face to points approachable from this labelled vertex."""
    center = atlas.xyz[i]
    n = sub(center, v)
    polar = n, dot(n, center) - atlas.weights[i]
    clipped = _clip([polygon], polar, False)
    if not clipped:
        return None
    face = clipped[0]
    if len(face) == 1:
        return (0, face[0], None) if atlas.power(face[0], i) == 0 else None
    if len(face) == 2:
        a, b = face
        d = sub(b, a)
        t = F(dot(sub(center, a), d), dot(d, d))
        return _section(atlas, i, face, 1, lambda: along(a, b, max(0, min(1, t))))
    return _section(atlas, i, face, 2, lambda: _nearest(center, face, normal))


def _cell_section(atlas, i, vertices, facets):
    """A free vertex sees a patch if the interior contains a blocked point."""
    center = atlas.xyz[i]

    def nearest():
        if all(height(plane, center) <= 0 for plane, _ in facets):
            return center
        return min(
            (_nearest(center, cycle, plane[0]) for plane, cycle in facets),
            key=lambda p: atlas.power(p, i),
        )

    return _section(atlas, i, vertices, 3, nearest)


def _region_contacts(atlas, ids, parts, walls, selected):
    """Retain the highest dimension per region and site, including tied sites."""
    # The affine corner test discards only strictly dominated sites. A
    # tied atom may have no full-dimensional power cell in this carrier.
    candidates = atlas._corner_values(ids, tuple(atlas.xyz[i] for i in ids))
    return _partition_contacts(atlas, parts, walls, selected, candidates)


def _partition_contacts(atlas, parts, walls, selected, candidates):
    """Classify limiting contacts on an explicitly supplied partition."""
    contacts: dict[int, dict[int, tuple]] = {r: {} for r in walls if r in selected}
    for i, vertices, facets, labels, _ in parts:
        owners: dict[int, list] = {}
        for v in sorted(vertices):
            if v in labels and labels[v] in contacts:
                owners.setdefault(labels[v], []).append(v)
        if not owners:
            continue
        own = _cell_section(atlas, i, vertices, facets)
        if own is None:
            continue
        dimension, limit, inner = own
        for rid, starts in owners.items():
            # For a patch, replace the free endpoint by this owner's vertex.
            # A tangent minimum is unique and approachable from every vertex.
            v = starts[0]
            start = limit if inner is None else v
            contacts[rid][i] = dimension, i, v, start, inner

        for j in candidates:
            if i == j or all(j in walls[r] for r in owners):
                continue
            plane = atlas.bisector(i, j)
            tied = [p for p in vertices if height(plane, p) == 0]
            if not tied:
                continue
            polygon = _cap(tied, plane[0])
            for rid, starts in owners.items():
                if j in walls[rid]:
                    continue
                for v in starts:
                    previous = contacts[rid].get(j, (-1,))[0]
                    if previous >= 1:
                        break
                    section = _tied_section(atlas, i, plane[0], polygon, v)
                    if section and section[0] > previous:
                        dim, a, b = section
                        contacts[rid][j] = dim, i, v, a, b
    for rid, found in contacts.items():
        if {i for i, hit in found.items() if hit[0] == 2} != walls[rid].keys():
            raise ArithmeticError('Limiting contacts and wall flux disagree')
    return contacts


def _crossing(atlas, i, a, b):
    """Approximate the unique contact for display after the exact decision."""
    if b is None:
        return a
    d = sub(b, a)
    s = atlas.power(a, i)
    u = dot(d, sub(atlas.xyz[i], a))
    # Scale the discriminant into (0, 1] and use the cancellation-free root.
    lo, hi = _root(1 - F(s * dot(d, d), u * u))
    return along(a, b, F(s, u) / (1 + (lo + hi) / 2))
