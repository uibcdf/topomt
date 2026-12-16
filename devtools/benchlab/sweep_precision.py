"""Bound the swept fraction of a partly resolved dry target tetrahedron."""

from dataclasses import replace
from fractions import Fraction as F
from math import prod

from devtools.benchlab.component_shore_reach import _box, _verified_regions
from devtools.benchlab.passage_banks import GROOVE, TUBE, _receive
from devtools.benchlab.shore_bounds import _checked_local
from devtools.benchlab.shore_reach import _check_received
from devtools.benchlab.swept_component import _target_sources
from devtools.benchlab.swept_union import (
    _bisect,
    _classify,
    _diff,
    _norm2,
    _precision,
    _scaled_sources,
)
from devtools.reference_validator.model import Tetrahedron
from devtools.reference_validator.verify._interval import _exact, _Interval, _outward
from devtools.reference_validator.verify.geometry import volume
from topomt._ackredit import attributed
from topomt.dfnd.data import DFNDData

_CASES = {
    GROOVE: (2.2, 3, {148: (109, 111, 113, 127), 550: (212, 214, 238, 239)}),
    TUBE: (1.4, 1, {2: (0, 1, 6, 8), 35: (7, 34, 35, 79)}),
}


def _fraction(values):
    """Exact tetrahedral fraction where a vertex-interpolated field is negative."""
    inside = [-v for v in values if v < 0]
    outside = [v for v in values if v >= 0]
    if not inside or not outside:
        return F(bool(inside))
    if len(inside) == 1:
        a = inside[0]
        return prod(F(a, a + c) for c in outside)
    if len(outside) == 1:
        c = outside[0]
        return 1 - prod(F(c, a + c) for a in inside)
    # Two vertices on either side. Triangulate the clipped prism into
    # three tetrahedra using the four edge crossing parameters.
    a, b = inside
    c, d = outside
    ac, ad = F(a, a + c), F(a, a + d)
    bc, bd = F(b, b + c), F(b, b + d)
    return ac * ad + (1 - ac) * bc * ad + (1 - ad) * bc * bd


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _support(simplex, center, cloud, outside2):
    """Minorize squared distance to the entire convex cloud minus outside2."""
    # Approximate the nearest point to the centroid. Any direction is safe
    # because the final support value uses every outer vertex.
    d = _diff(center, min(cloud, key=lambda p: _norm2(_diff(center, p))))
    for _ in range(3):
        v = _diff(center, max(cloud, key=lambda p: _dot(d, p)))
        delta = _diff(v, d)
        step = -_dot(d, delta)
        if step <= 0:
            break
        size = _norm2(delta)
        d = tuple(x + y * min(step, size) // size for x, y in zip(d, delta))
    offset = 2 * max(_dot(d, p) for p in cloud) + _norm2(d) + outside2
    return [2 * _dot(d, v) - offset for v in simplex]


def _partial(simplex, candidates, inside2, outside2):
    """Intersect a sufficient and a necessary affine test with the simplex."""
    center = tuple(sum(coords) // 4 for coords in zip(*simplex))
    best = None
    outer = None
    stack = list(candidates)
    while stack:
        inner, cloud, children = stack.pop()
        for p in inner:
            key = _norm2(_diff(center, p)), p
            if best is None or key < best:
                best = key
        if children:
            stack.extend(children)
            continue
        values = _support(simplex, center, cloud, outside2)
        # Interpolating the vertex minima minorizes every affine support,
        # including where the nearest source changes inside the simplex.
        outer = values if outer is None else list(map(min, outer, values))
    if outer is None:
        raise ArithmeticError('Expected a surviving outer enclosure')
    lower = F()
    if best is not None:
        # Convexity upper-bounds the squared distance to one fixed pose.
        lower = _fraction([_norm2(_diff(v, best[1])) - inside2 for v in simplex])
    return _outward(_Interval(lower, _fraction(outer)), 48)


def _cut_volume(vertices, probe, sources, depth):
    """Compare whole and cut undecided leaves on the same disjoint partition."""
    domain = Tetrahedron(tuple(vertices))
    encode, groups, inside2, outside2 = _scaled_sources(
        domain.vertices, probe, (sources, []), depth
    )
    stack = [(tuple(map(encode, domain.vertices)), depth, groups[0])]
    leaves = covered = partial = 0
    cut = _exact(0)
    while stack:
        simplex, left, candidates = stack.pop()
        remaining = _classify(simplex, candidates, inside2, outside2)
        if left and remaining:
            stack.extend((piece, left - 1, remaining) for piece in _bisect(simplex))
            continue
        leaves += 1
        if remaining is None:
            covered += 1 << left
        elif remaining:
            partial += 1
            cut += _partial(simplex, remaining, inside2, outside2)
    unit = _exact(volume(domain) / (1 << depth))
    return dict(
        leaves=leaves,
        partial=partial,
        whole=unit * _Interval(F(covered), F(covered + partial)),
        cut=unit * (_exact(covered) + cut),
    )


def _assess(bounds, cell_nm3):
    """Apply the joint absolute, cell and occupied-volume budgets for this study."""
    return _precision(bounds, min(F(1, 2000), cell_nm3 / 20, bounds.lower / 10))


def _selected(model, data, targets, source_depth):
    """Qualify individual dry supports and all declared wet sources."""
    _check_received(model, data)
    graph = data.raw['region_graph']
    if len(graph['components']) != 1:
        raise ValueError('This experiment requires one component')
    xyz = {a.source_id: a.center for a in model.atoms}
    ids = data.network.atom_indices_map
    cells = []
    for tid, atoms in targets.items():
        cell = graph['cells'][tid]
        mesh = data.network.tetra_atoms[tid]
        if (
            cell['tetrahedron_id'] != tid
            or cell['region_ids']
            or tuple(sorted(cell['atom_indices'])) != atoms
            or tuple(sorted(int(ids[j]) for j in mesh)) != atoms
            or sum(tid in b.node_indices for b in data.dfn.components.dry) != 1
        ):
            raise ValueError('Unexpected dry carrier')
        domain = Tetrahedron(tuple(xyz[i] for i in atoms))
        if _checked_local(model, domain)[2]['n_components']:
            raise ValueError('Expected a dry carrier')
        bare = _checked_local(replace(model, probe=F()), domain)[2]
        cells.append(
            dict(
                tid=tid,
                vertices=domain.vertices,
                cell_nm3=volume(domain),
                bare_regions=bare['n_components'],
            )
        )
    regions = _verified_regions(model, graph)
    select = _target_sources(
        model,
        regions,
        graph['components'][0]['region_ids'],
        source_depth,
        target_boxes=tuple(_box(row['vertices']) for row in cells),
    )
    for row in cells:
        row['sources'] = select(Tetrahedron(row['vertices']))
    return cells


@attributed('geometry', route='benchlab', retain=False)
def _passage(case, source_depth=2):
    """Freeze the positive shore and the deepest dry control before integration."""
    radius, shore, targets = _CASES[case]
    model, original, _, _ = _receive(case, radius, 'python')
    query = original.dfn.query.replace(dry_adjacency='positive_area')
    raw = original.network.get_topography(query=query, backend='python', workers=1)
    data = DFNDData(original.network, raw)
    reached, control = targets
    depths = {
        i: d
        for bank in data.dfn.components.dry
        for i, d in bank.wet_depth_by_tetrahedron.items()
        if d is not None
    }
    if min(depths, key=lambda i: (-depths[i], i)) != control:
        raise ValueError('Different dry depth control')
    if [
        r['tetrahedron_id']
        for r in data.raw['dry_interfaces']
        if r['dry_interface_id'] == shore and r['interface_kind'] == 'shore'
    ] != [reached]:
        raise ValueError('Different positive control')
    return model.probe, _selected(model, data, targets, source_depth)
