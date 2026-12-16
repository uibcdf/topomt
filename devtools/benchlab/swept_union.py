"""Bound local, remote and combined probe sweeps on fixed convex supports."""

from dataclasses import dataclass, replace
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import lcm

from devtools.benchlab.component_shore_reach import (
    _box,
    _lower2,
    _overlap,
    _verified_regions,
)
from devtools.benchlab.shore_bounds import _checked_local, _checked_shore, _root
from devtools.benchlab.shore_reach import _inward, _minus, _nearest, _shore_inputs
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Tetrahedron, point, scalar
from devtools.reference_validator.verify._interval import _exact, _Interval, _sqrt
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from devtools.reference_validator.verify.geometry import volume as _volume
from devtools.reference_validator.verify.polytope import (
    _canonical,
    _cross,
    _dot,
    _vertices,
)


@dataclass(frozen=True)
class _Source:
    """Free poses and vertices of a convex outer bound on their region."""

    inner: tuple
    outer: tuple
    children: tuple = ()


def _enclose(vertices, selected, atom, radius2):
    """Enclose a free subset of one power cell by bracketing chord exits."""
    inner = {vertices[i] for i in selected}
    outer = set(inner)
    for i in selected:
        x = vertices[i]
        c = _squared(x, atom) - radius2
        if c <= 0:
            raise ValueError('Expected a strictly free power vertex')
        for y in vertices:
            if y == x:
                continue
            delta = _minus(y, x)
            a = _dot(delta, delta)
            b = _dot(delta, _minus(atom, x))
            if b <= 0:
                continue
            # On the decreasing half of the quadratic, even an isolated
            # tangency ends the connected free interval from x.
            t = min(F(1), b / a)
            if c + t * (a * t - 2 * b) > 0:
                continue
            aa, bb = a * t * t, 2 * b * t
            scale = lcm(aa.denominator, bb.denominator, c.denominator)
            n = 1 << 40
            A, B, C = int(aa * scale), int(bb * scale) * n, int(c * scale) * n * n
            lo, hi = 0, n
            while hi - lo > 1:
                m = (lo + hi) // 2
                if (A * m - B) * m + C > 0:
                    lo = m
                else:
                    hi = m
            for dest, k in ((inner, lo), (outer, hi)):
                dest.add(point([u + d * (t * k / n) for u, d in zip(x, delta)]))
    return _Source(tuple(sorted(inner)), tuple(sorted(outer)))


def _requested_width(max_width):
    requested = scalar(max_width)
    if requested < 0:
        raise ValueError('Expected a nonnegative interval width')
    return requested


def _precision(interval, max_width):
    """Compare an absolute width in the units of the requested measure."""
    width = interval.upper - interval.lower
    requested = _requested_width(max_width)
    return dict(
        bounds=interval,
        width=width,
        max_width=requested,
        status='met' if width <= requested else 'unresolved',
    )


def _check_source_depth(depth):
    if type(depth) is not int or not 0 <= depth <= 6:
        raise ValueError('Expected a source depth between 0 and 6')


def _refine(cell, atom, probe, labels, owner, depth, *, target_boxes=()):
    """Split a checked power cell while preserving each original region ID."""
    _check_source_depth(depth)
    radius2 = (atom.radius + probe) ** 2

    def visit(vertices, planes, remaining):
        selected = [
            j
            for j, x in enumerate(vertices)
            if _squared(x, atom.center) > radius2
            and labels[x if x in labels else _root(cell, atom, x)] == owner
        ]
        if not selected:
            return None
        source = _enclose(vertices, selected, atom.center, radius2)
        if not remaining:
            return source
        # Bisect the span of the possible centers. Clip the actual power
        # cell, never the convex enclosure of a curved free region.
        box = _box(source.outer)
        # Keep the root proof but avoid constructing an unused tree.
        # The target selector will reject it by the same exact gap.
        if (
            remaining == depth
            and target_boxes
            and all(_lower2(box, target) >= probe**2 for target in target_boxes)
        ):
            return source
        axis = max(range(3), key=lambda i: box[i][1] - box[i][0])
        lo, hi = box[axis]
        if lo == hi:
            return source
        cut = _canonical((*[F(i == axis) for i in range(3)], (lo + hi) / 2))
        children = []
        for plane in (cut, tuple(-v for v in cut)):
            refined = (*planes, plane)
            child = visit(_vertices(refined, HullLimits()), refined, remaining - 1)
            if child is not None:
                children.append(child)
        if not children:
            raise ArithmeticError('Both children lost a free parent region')
        return replace(source, children=tuple(children))

    return visit(cell['vertices'], cell['support_planes'], depth)


def _norm2(v):
    x, y, z = v
    return x * x + y * y + z * z


def _diff(a, b):
    return a[0] - b[0], a[1] - b[1], a[2] - b[2]


def _separate(cloud, simplex, radius2):
    """Search for a support plane. Only an exact separating gap prunes a source."""
    d = _diff(cloud[0], simplex[0])
    for _ in range(8):
        a, b, c = d

        def project(v):
            return a * v[0] + b * v[1] + c * v[2]

        w = _diff(min(cloud, key=project), max(simplex, key=project))
        product = project(w)
        if product > 0 and product**2 >= radius2 * _norm2(d):
            return True
        if _norm2(w) <= radius2:
            return False
        # Move toward the origin on the segment between the current
        # direction and a support point. Direction rounding only affects cost.
        e = _diff(w, d)
        length = _norm2(e)
        if not length:
            return False
        step = max(0, min(length, -project(e)))
        d = tuple(u + v * step // length for u, v in zip(d, e))
    return False


def _classify(simplex, sources, inside2, outside2):
    # None denotes a fully covered parent, () an excluded parent.
    if not sources:
        return sources
    keep = []
    for inner, outer, children in sources:
        if any(all(_norm2(_diff(x, v)) < inside2 for v in simplex) for x in inner):
            return None
        if _separate(outer, simplex, outside2):
            continue
        if children:
            children = _classify(simplex, children, inside2, outside2)
            if children is None:
                return None
            if not children:
                continue
        keep.append((inner, outer, children))
    return tuple(keep)


def _bisect(simplex):
    i, j = max(
        combinations(range(len(simplex)), 2),
        key=lambda ij: _norm2(_diff(simplex[ij[0]], simplex[ij[1]])),
    )
    mid = tuple((a + b) // 2 for a, b in zip(simplex[i], simplex[j]))
    for k in (i, j):
        child = list(simplex)
        child[k] = mid
        yield tuple(child)


def _check_target_depth(depth):
    if type(depth) is not int or not 0 <= depth <= 20:
        raise ValueError('Expected a depth between 0 and 20')


def _scaled_sources(vertices, probe, sources, depth):
    """Share an exact target lattice and conservative source rounding."""
    _check_target_depth(depth)
    if probe <= 0 or len(sources) != 2:
        raise ValueError('Expected a positive probe and two source groups')
    unit = lcm(probe.denominator, *(v.denominator for x in vertices for v in x))
    scale = unit << (depth + 48)
    radius = int(probe * scale)

    def encode(x):
        return tuple((v.numerator * scale) // v.denominator for v in x)

    def encode_source(source):
        return (
            tuple(map(encode, source.inner)),
            tuple(map(encode, source.outer)),
            tuple(map(encode_source, source.children)),
        )

    groups = tuple(tuple(dict.fromkeys(map(encode_source, side))) for side in sources)
    # Targets and midpoints are exact. Flooring any source coordinate
    # moves the point by less than two integer units in Euclidean norm.
    inside2, outside2 = max(0, radius - 2) ** 2, (radius + 2) ** 2
    return encode, groups, inside2, outside2


def _measure(vertices, probe, sources, *, volume=False, depth=10):
    """Accumulate a disjoint binary partition, keeping undecided leaves."""
    encode, groups, inside2, outside2 = _scaled_sources(vertices, probe, sources, depth)
    if volume:
        total = _exact(_volume(Tetrahedron(tuple(vertices))))
        parts = [(vertices, F(1))]
    else:
        if len(vertices) < 3 or len(set(vertices)) != len(vertices):
            raise ValueError('Expected a single polygon with distinct vertices')
        a = vertices[0]
        fans = [(a, b, c) for b, c in zip(vertices[1:-1], vertices[2:])]
        normals = [_cross(_minus(b, a), _minus(c, a)) for _, b, c in fans]
        n = tuple(map(sum, zip(*normals)))
        n2 = _dot(n, n)
        if not n2 or any(_dot(n, _minus(v, a)) for v in vertices):
            raise ValueError('Invalid planar support')
        total = _sqrt(n2 / 4, 96)
        parts = [
            (tri, _dot(normal, n) / n2)
            for tri, normal in zip(fans, normals)
            if any(normal)
        ]
        if any(
            _dot(n, _cross(_minus(v, u), _minus(x, u))) < 0
            for u, v in zip(vertices, vertices[1:] + vertices[:1])
            for x in vertices
        ):
            raise ValueError('Invalid polygon order')

    names = ('local', 'remote', 'union', 'overlap')
    low, high = [F(0)] * 4, [F(0)] * 4
    leaves = 0
    stack = [(tuple(map(encode, tri)), w, depth, groups) for tri, w in parts]
    while stack:
        simplex, weight, left, candidates = stack.pop()
        local, remote = (_classify(simplex, g, inside2, outside2) for g in candidates)
        if left and (local or remote):
            stack.extend(
                (child, weight / 2, left - 1, (local, remote))
                for child in _bisect(simplex)
            )
            continue
        leaves += 1
        for counts, a, b in (
            (low, local is None, remote is None),
            (high, local != (), remote != ()),
        ):
            for i, yes in enumerate((a, b, a or b, a and b)):
                if yes:
                    counts[i] += weight
    return dict(
        total=total,
        leaves=leaves,
        **{key: total * _Interval(lo, hi) for key, lo, hi in zip(names, low, high)},
    )


def _region_sources(model, regions, depth, *, target_boxes=()):
    """Keep only a bounded per-query cache of labeled source enclosures."""
    _check_source_depth(depth)
    atoms = {a.source_id: a for a in model.atoms}

    @lru_cache(maxsize=max(2, 128 >> depth))
    def enclosures(i):
        _, cells, labels = regions[i]
        result = []
        for cell in cells:
            if not cell['free_vertices']:
                continue
            cloud = _refine(
                cell,
                atoms[cell['atom_id']],
                model.probe,
                labels,
                i,
                depth,
                target_boxes=target_boxes,
            )
            if cloud is not None:
                result.append((_box(cloud.outer), cloud))
        return result

    return enclosures


def _targets(model, data, *, interface_id=None, source_depth=0):
    """Build the checked partitions once for a single received query."""
    entries = [
        e
        for e in _shore_inputs(model, data)
        if interface_id is None or e[0]['dry_interface_id'] == interface_id
    ]
    graph = data.raw['region_graph']
    regions = _verified_regions(model, graph)
    dry_lookup = lru_cache(maxsize=32)(_checked_local)
    enclosures = _region_sources(model, regions, source_depth)

    boxes = {i: _box(full.domain.vertices) for i, (full, _, _) in regions.items()}
    for row, wet, dry, _, polygon in entries:
        triangle, _ = _checked_shore(model, wet, dry, polygon, 8, dry_lookup)
        box = _box(dry.vertices)
        incident = row['target_region_ids']
        if (
            not incident
            or incident != graph['cells'][row['neighbor_tetrahedron_id']]['region_ids']
        ):
            raise ValueError('Missing incident region owners')
        for parent in graph['components']:
            if not set(incident).intersection(parent['region_ids']):
                continue
            groups: tuple[list, list] = ([], [])
            for i in parent['region_ids']:
                if _lower2(box, boxes[i]) >= model.probe**2:
                    continue
                for extent, cloud in enclosures(i):
                    if _lower2(box, extent) < model.probe**2:
                        groups[int(i not in incident)].append(
                            (i, regions[i][0].domain, cloud)
                        )
            yield dict(
                interface_id=row['dry_interface_id'],
                component_id=parent['id'],
                polygon=polygon,
                triangle=triangle,
                dry=dry,
                groups=groups,
            )


def _shared(model, target):
    """Find two verified poses covering the same face and dry interior points."""
    polygon = target['polygon']
    box = _box(polygon)
    radius2 = model.probe**2

    def candidates(group):
        seen = set()
        for i, domain, source in group:
            for x in source.inner:
                if (i, x) in seen:
                    continue
                seen.add((i, x))
                if _lower2(box, _box([x])) >= radius2:
                    continue
                q = _nearest(x, polygon, target['triangle'])
                if _squared(x, q) < radius2:
                    yield i, domain, x, dict(center_nm=x, beach_nm=q)

    local, remote = target['groups']
    # Project other poses lazily. Keep their order if a second local
    # trial is needed and stop as soon as both witnesses are proved.
    others: list[tuple] = []
    for j, a in enumerate(candidates(local)):
        for b in candidates(remote) if j == 0 else others:
            if j == 0:
                others.append(b)
            common = _overlap(a[3], b[3], target['dry'], model.probe)
            if common is None:
                continue
            # Boundary centers may coincide. Move both inside their own
            # source cells, including when they came from one shared port.
            for k in (12, 24, 48, 96, 192):
                q = _inward(common['beach_nm'], polygon, k)
                y = common['past_beach_nm']
                poses = []
                for i, domain, x, _ in (a, b):
                    center = _inward(x, domain.vertices, k)
                    if max(
                        _squared(center, v) for v in (q, y)
                    ) >= radius2 or not segment_is_free(
                        replace(model, domain=domain), x, center
                    ):
                        break
                    poses.append((i, center))
                if len(poses) == 2:
                    return dict(poses=poses, beach_nm=q, past_beach_nm=y)
    return None


def _measures(target, probe, *, area_depth=10, volume_depth=14):
    sources = tuple([s for _, _, s in group] for group in target['groups'])
    return dict(
        area_nm2=_measure(target['polygon'], probe, sources, depth=area_depth),
        volume_nm3=_measure(
            target['dry'].vertices, probe, sources, depth=volume_depth, volume=True
        ),
    )


def _study(
    model,
    data,
    interface_id,
    component_id,
    *,
    area_depth=10,
    volume_depth=14,
    source_depth=0,
):
    """Measure one incident component on a shore and its entire dry neighbor."""
    (target,) = [
        t
        for t in _targets(
            model, data, interface_id=interface_id, source_depth=source_depth
        )
        if t['component_id'] == component_id
    ]
    return _measures(
        target, model.probe, area_depth=area_depth, volume_depth=volume_depth
    )
