"""Exact isolated-cell experiments on strict spherical probe-center access in nm."""

from dataclasses import replace
from fractions import Fraction

from devtools.reference_validator.model import Atom, Model, Tetrahedron, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify import verify
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.polytope import _cross, _dot

Point = tuple[Fraction, Fraction, Fraction]


def _difference(a: Point, b: Point) -> Point:
    return a[0] - b[0], a[1] - b[1], a[2] - b[2]


def _power(x: Point, atom: Atom, probe: Fraction) -> Fraction:
    return _squared(x, atom.center) - (atom.radius + probe) ** 2


def _clip(
    corners: tuple[Point, ...], normal: Point, offset: Fraction
) -> tuple[Point, ...]:
    """Clip an ordered convex polygon or segment to normal · x + offset <= 0."""
    values = [_dot(normal, x) + offset for x in corners]
    kept = []
    for i, end in enumerate(corners):
        start = corners[i - 1]
        a, b = values[i - 1], values[i]
        if a * b < 0:
            t = a / (a - b)
            kept.append(point([u + t * (v - u) for u, v in zip(start, end)]))
        if b <= 0:
            kept.append(end)
    return tuple(dict.fromkeys(kept))


def _bisector(a: Atom, b: Atom, probe: Fraction) -> tuple[Point, Fraction]:
    # Difference of powers is affine; the coordinate-squared terms cancel.
    normal = point([2 * d for d in _difference(b.center, a.center)])
    offset = (
        _dot(a.center, a.center)
        - (a.radius + probe) ** 2
        - _dot(b.center, b.center)
        + (b.radius + probe) ** 2
    )
    return normal, offset


def pair_covers_section(
    model: Model, triangle: tuple[Point, Point, Point], pair: tuple[Atom, Atom]
) -> bool:
    """Test whether the two expanded balls cover the entire triangular cut."""
    a, b, c = triangle
    if not any(_cross(_difference(b, a), _difference(c, a))):
        raise ValueError('A section requires a nondegenerate triangle')
    first, second = pair
    for owner, other in ((first, second), (second, first)):
        corners = _clip(triangle, *_bisector(owner, other, model.probe))
        # On this polygon the owner's ball covers all points iff it covers its vertices.
        if any(_power(x, owner, model.probe) > 0 for x in corners):
            return False
    return True


def _edge_clear(a: Point, b: Point, owner: Atom, probe: Fraction) -> bool:
    """Check the whole edge in its owner's power cell; endpoints are strictly free."""
    v = _difference(b, a)
    norm = _dot(v, v)
    along = _dot(_difference(owner.center, a), v)
    return not 0 < along < norm or _power(a, owner, probe) * norm > along**2


def _boundary_count(
    faces: list[tuple[Point, ...]], atoms: tuple[Atom, ...], probe: Fraction
) -> int:
    """Glue exact free polygon skeletons on the specified faces or edge."""
    if not atoms:
        return 1
    neighbors: dict[Point, set[Point]] = {}
    for face in faces:
        values = {a: tuple(_power(x, a, probe) for x in face) for a in atoms}
        # A strict dominator at every corner dominates throughout this face.
        owners = [
            a
            for a in atoms
            if not any(
                all(y < x for x, y in zip(values[a], values[b]))
                for b in atoms
                if b != a
            )
        ]
        for a in owners:
            polygon = face
            for b in owners:
                if any(x > y for x, y in zip(values[a], values[b])):
                    polygon = _clip(polygon, *_bisector(a, b, probe))
                    if not polygon:
                        break
            free = {x for x in polygon if _power(x, a, probe) > 0}
            for x in free:
                neighbors.setdefault(x, set())
            for i, x in enumerate(polygon):
                y = polygon[i - 1]
                if x in free and y in free and _edge_clear(x, y, a, probe):
                    neighbors[x].add(y)
                    neighbors[y].add(x)
    unseen = set(neighbors)
    count = 0
    while unseen:
        stack = [unseen.pop()]
        count += 1
        while stack:
            new = neighbors[stack.pop()] & unseen
            unseen.difference_update(new)
            stack.extend(new)
    return count


def count_edge_intervals(model: Model, edge: tuple[Point, Point]) -> int:
    """Count connected free intervals along an edge using all supplied atoms."""
    if edge[0] == edge[1]:
        raise ValueError('An edge requires two distinct endpoints')
    return _boundary_count([edge], model.atoms, model.probe)


def _power_center(
    vertices: tuple[Atom, ...], probe: Fraction
) -> tuple[Point, Fraction]:
    origin = vertices[0]
    directions = [_difference(a.center, origin.center) for a in vertices[1:]]
    u, v, w = directions
    cofactors = (_cross(v, w), _cross(w, u), _cross(u, v))
    det = _dot(u, cofactors[0])
    origin_weight = (origin.radius + probe) ** 2
    rhs = [
        (_dot(d, d) + origin_weight - (a.radius + probe) ** 2) / 2
        for d, a in zip(directions, vertices[1:])
    ]
    center = point(
        [
            origin.center[k] + sum(b * n[k] for b, n in zip(rhs, cofactors)) / det
            for k in range(3)
        ]
    )
    return center, _power(center, origin, probe)


def count_regions(model: Model) -> tuple[int, str]:
    """Count local free components and name the geometric rule that resolved them.

    The input domain must be a nondegenerate tetrahedron spanned by four of the
    supplied atoms. Radii may differ. Exact obstacle contact blocks the center.
    The molecular tetrahedra, their adjacency and the public DFND graph are
    supplied or interpreted separately by the caller.
    """
    if not isinstance(model.domain, Tetrahedron):
        raise ValueError('Expected a tetrahedral domain')
    corners = model.domain.vertices
    sites = {a.center: a for a in sorted(model.atoms, key=lambda a: a.radius)}
    if any(v not in sites for v in corners):
        raise ValueError('Each domain vertex must be an atomic center')
    center, power = _power_center(tuple(sites[v] for v in corners), model.probe)
    if power <= 0:
        return 0, 'power_bound'

    candidates = list(model.atoms)
    visible = []
    for i, opposite in enumerate(corners):
        face = tuple(x for j, x in enumerate(corners) if i != j)
        a, b, c = face
        normal = _cross(_difference(b, a), _difference(c, a))
        if _dot(normal, _difference(opposite, a)) > 0:
            normal = point([-v for v in normal])
        offset = _dot(normal, a)
        norm = _dot(normal, normal)
        height = _dot(normal, center) - offset
        if height > 0:
            if height**2 >= power * norm:
                return 0, 'power_bound'
            visible.append(face)
        # This atom's expanded ball misses the tetrahedron if an outward plane
        # separates its center from the tetrahedron by more than its radius.
        candidates = [
            atom
            for atom in candidates
            if (d := _dot(normal, atom.center) - offset) <= 0
            or d * d <= norm * (atom.radius + model.probe) ** 2
        ]
    local_atoms = tuple(candidates)
    if all(_power(center, atom, model.probe) >= power for atom in local_atoms):
        if not visible:
            return 1, 'power_center'
        return _boundary_count(visible, local_atoms, model.probe), 'visible_faces'

    local = replace(model, atoms=local_atoms)
    result = verify(local, topology_certificate(local))
    return result['n_components'], 'power_cells'
