"""Make untrusted integer clipping proposals for the power-cell checker."""

from collections.abc import Callable
from fractions import Fraction as F
from itertools import combinations
from math import gcd, lcm

from devtools.reference_validator.model import Atom, Model, encode_point, point
from devtools.reference_validator.power_cells import _assemble
from devtools.reference_validator.power_contracts import (
    PowerLimits,
    bounding_box,
    bounding_planes,
    domain_planes,
)
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.polytope import _integer_coordinates


def _lift(p):
    xyz, d = _integer_coordinates(p)
    return (*xyz, d)


def _side(plane, p):
    a, b, c, d = plane
    x, y, z, w = p
    return a * x + b * y + c * z - d * w


def _cell(model, atom, planes, limits):
    # Weighted cells may disappear. Reject cuts that leave no interior.
    # Two different tight planes along a segment define its edge.
    box = set(bounding_planes(model))
    active = {
        _lift(v): {p for p in box if _side(p, _lift(v)) == 0}
        for v in bounding_box(model).vertices
    }
    site = _lift(atom.center)

    def distance2(p):
        a, b, c, _ = p
        return F(_side(p, site) ** 2, a * a + b * b + c * c)

    # Cut the nearest planes first, then consider every remaining plane.
    for cut in sorted((p for p in planes if p not in box), key=distance2):
        sides = {v: _side(cut, v) for v in active}
        if max(sides.values()) < 0:
            continue
        if min(sides.values()) >= 0:
            raise ValueError('Expected full-dimensional shell cells')
        kept = {
            v: fs if sides[v] < 0 else fs | {cut}
            for v, fs in active.items()
            if sides[v] <= 0
        }
        for a, sa in sides.items():
            if sa >= 0:
                continue
            for b, sb in sides.items():
                if sb <= 0:
                    continue
                shared = active[a] & active[b]
                if len(shared) >= 2:
                    raw = tuple(sb * x - sa * y for x, y in zip(a, b, strict=True))
                    divisor = gcd(*raw)
                    kept[tuple(x // divisor for x in raw)] = shared | {cut}
        active = kept
        if len(active) > limits.max_vertices_per_cell:
            raise ValueError('Shell proposal exceeded the vertex budget')
    support = box.union(*active.values())
    if len(support) > limits.max_support_planes:
        raise ValueError('Shell proposal exceeded the plane budget')
    vertices = sorted(
        (point([F(x, w), F(y, w), F(z, w)]), fs) for (x, y, z, w), fs in active.items()
    )
    edges = [
        (i, j)
        for i, j in combinations(range(len(vertices)), 2)
        if len(vertices[i][1] & vertices[j][1]) >= 2
    ]
    center = atom.center
    threshold = (atom.radius + model.probe) ** 2
    free = [i for i, (v, _) in enumerate(vertices) if _squared(center, v) > threshold]
    # This prediction uses only the owner. CheckedTopology later checks
    # source powers, all planes and whole segments against every atom.
    clear = [
        [i, j]
        for i, j in edges
        if i in free
        and j in free
        and _squared(center, _closest(center, vertices[i][0], vertices[j][0]))
        > threshold
    ]
    return dict(
        atom_id=atom.source_id,
        support=[i for i, p in enumerate(planes) if p in support],
        vertices=[encode_point(v) for v, _ in vertices],
        edges=[list(e) for e in edges],
        free_vertices=free,
        free_edges=clear,
    )


def uniform_planes(model: Model) -> Callable[[Atom], tuple]:
    """Cache exact integer sites for the unweighted halfspace proposal."""
    if len({a.radius for a in model.atoms}) != 1:
        raise ValueError('Expected equal radii before cancelling power weights')
    return _weighted_planes(model)


def _weighted_planes(model: Model) -> Callable[[Atom], tuple]:
    scale = lcm(
        *(
            x.denominator
            for a in model.atoms
            for x in (*a.center, a.radius + model.probe)
        )
    )
    sites = {}
    for atom in model.atoms:
        p = tuple(x.numerator * (scale // x.denominator) for x in atom.center)
        radius = (atom.radius + model.probe) * scale
        sites[atom] = (*p, sum(x * x for x in p) - radius.numerator**2)
    external = set(domain_planes(model)) | set(bounding_planes(model))

    def planes(owner):
        # With sites in units of 1/scale the RHS is an integer. Keep
        # plane normals in the original nm coordinate system.
        x, y, z, q = sites[owner]
        rows = external.copy()
        for u, v, w, r in sites.values():
            a, b, c, d = (
                2 * scale * (u - x),
                2 * scale * (v - y),
                2 * scale * (w - z),
                r - q,
            )
            if a or b or c:
                g = gcd(a, b, c, d)
                rows.add((a // g, b // g, c // g, d // g))
        return tuple(sorted(rows))

    return planes


def propose(model: Model, *, limits: PowerLimits = PowerLimits()) -> dict:
    """Propose complete shell cells for verification by CheckedTopology."""
    if len({a.radius for a in model.atoms}) != 1:
        raise ValueError('Expected uniform shell radii')
    return propose_weighted(model, limits=limits)


def propose_weighted(model: Model, *, limits: PowerLimits = PowerLimits()) -> dict:
    """Propose full-dimensional cells with distinct sites and expanded radii.

    Empty or lower-dimensional cells are outside this proposal's scope.
    The independent reader must verify every source inequality and edge.
    """
    if not 0 < len(model.atoms) <= limits.max_atoms or len(
        {a.center for a in model.atoms}
    ) != len(model.atoms):
        raise ValueError('Expected bounded input with distinct sites')
    cells = []
    constraints = _weighted_planes(model)
    steps = vertices = edges = 0
    for atom in sorted(model.atoms, key=lambda a: a.source_id):
        planes = constraints(atom)
        steps += len(planes)
        if steps > limits.max_clip_steps:
            raise ValueError('Shell proposal exceeded the clipping budget')
        cell = _cell(model, atom, planes, limits)
        vertices += len(cell['vertices'])
        edges += len(cell['edges'])
        if vertices > limits.max_total_vertices or edges > limits.max_edges:
            raise ValueError('Shell proposal exceeded the vertex/edge budget')
        cells.append(cell)
    return _assemble(model, cells)
