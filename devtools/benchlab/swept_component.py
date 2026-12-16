"""Bound probe-body volume inside all dry cells of a checked hull."""

from itertools import combinations
from math import lcm

from devtools.benchlab.component_shore_reach import _box, _lower2, _verified_regions
from devtools.benchlab.dry_banks import _verify
from devtools.benchlab.shore_bounds import _checked_local
from devtools.benchlab.shore_reach import _check_received
from devtools.benchlab.swept_union import (
    _check_source_depth,
    _check_target_depth,
    _diff,
    _measure,
    _precision,
    _region_sources,
    _requested_width,
)
from devtools.reference_validator.model import HullDomain, Tetrahedron
from devtools.reference_validator.verify._interval import _exact
from devtools.reference_validator.verify.geometry import volume
from devtools.reference_validator.verify.polytope import _cross, _det, _dot


def _disjoint(left, right):
    """Require a separating plane for the two tetrahedral interiors."""

    def axes():
        for vertices in (left, right):
            for a, b, c in combinations(vertices, 3):
                yield _cross(_diff(b, a), _diff(c, a))
        for a, b in combinations(left, 2):
            for c, d in combinations(right, 2):
                yield _cross(_diff(b, a), _diff(d, c))

    for axis in axes():
        if any(axis):
            u = [_dot(axis, p) for p in left]
            v = [_dot(axis, p) for p in right]
            if max(u) <= min(v) or max(v) <= min(u):
                return True
    return False


def _dry_support(model, data, *, coverage=None):
    """Reconcile the full mesh, certified hull and recorded dry carriers."""
    _check_received(model, data)
    if not isinstance(model.domain, HullDomain):
        raise ValueError('Expected a checked center hull')
    cells = data.raw['region_graph']['cells']
    mesh = data.network.tetra_atoms
    if len(cells) != len(mesh):
        raise ValueError('Incomplete mesh')
    ids = data.network.atom_indices_map
    xyz = {a.source_id: a.center for a in model.atoms}
    scale = lcm(*(v.denominator for x in xyz.values() for v in x))
    coords = {i: tuple(int(v * scale) for v in x) for i, x in xyz.items()}
    parts: list[tuple] = []
    total = 0
    dry = {}
    for i, cell in enumerate(cells):
        atoms = tuple(sorted(int(ids[j]) for j in mesh[i]))
        if (
            cell['tetrahedron_id'] != i
            or len(set(atoms)) != 4
            or sorted(cell['atom_indices']) != list(atoms)
        ):
            raise ValueError('Inconsistent mesh carrier')
        vertices = tuple(coords[a] for a in atoms)
        det = _det(*(_diff(x, vertices[0]) for x in vertices[1:]))
        if (det == 0) != (cell['rule'] == 'flat') or (not det and cell['region_ids']):
            raise ValueError('Inconsistent flat carrier')
        if not det:
            continue
        box = _box(vertices)
        for old, other in parts:
            if any(hi <= a or b <= lo for (lo, hi), (a, b) in zip(box, old)):
                continue
            if not _disjoint(vertices, other):
                raise ValueError('Carrier interiors overlap')
        parts.append((box, vertices))
        total += abs(det)
        if not cell['region_ids']:
            domain = Tetrahedron(tuple(xyz[a] for a in atoms))
            if coverage is None and _checked_local(model, domain)[2]['n_components']:
                raise ValueError('Expected a dry carrier')
            dry[i] = domain

    if total != 6 * scale**3 * volume(model.domain):
        raise ValueError('Mesh does not cover the checked hull')
    seen: set[int] = set()
    for bank in data.dfn.components.dry:
        members = bank.node_indices
        if (
            len(set(members)) != len(members)
            or seen.intersection(members)
            or not set(members).issubset(dry)
            or sorted(tuple(sorted(cells[i]['atom_indices'])) for i in members)
            != sorted(map(tuple, bank.tetrahedron_support))
        ):
            raise ValueError('Inconsistent dry support')
        seen.update(members)
    if seen != dry.keys():
        raise ValueError('Missing dry support')
    if coverage is not None:
        # Recheck every split and every expanded-ball witness on this input.
        # The tree depends on the order of the four source atoms.
        keys = [tuple(sorted(cells[i]['atom_indices'])) for i in dry]
        if set(keys) != coverage.keys():
            raise ValueError('Different dry coverage support')
        _verify(model, list(dry.values()), [coverage[k] for k in keys])
    return dry


def _target_sources(model, regions, ids, source_depth, *, target_boxes=()):
    """Filter one parent's enclosures using conservative target box gaps."""
    enclosures = _region_sources(
        model, regions, source_depth, target_boxes=target_boxes
    )
    boxes = {i: _box(regions[i][0].domain.vertices) for i in ids}
    radius2 = model.probe**2

    def select(domain):
        box = _box(domain.vertices)
        return [
            source
            for i, region_box in boxes.items()
            if _lower2(box, region_box) < radius2
            for extent, source in enclosures(i)
            if _lower2(box, extent) < radius2
        ]

    return select


def _component_volume(
    model, data, component_id, *, max_width_nm3, volume_depth=10, source_depth=0
):
    """Measure the union for one parent, including cells without shores."""
    _check_source_depth(source_depth)
    _check_target_depth(volume_depth)
    requested = _requested_width(max_width_nm3)
    graph = data.raw['region_graph']
    owners = [c for c in graph['components'] if c['id'] == component_id]
    if len(owners) != 1:
        raise ValueError('Expected a unique component ID')
    dry = _dry_support(model, data)
    regions = _verified_regions(model, graph)
    select = _target_sources(model, regions, owners[0]['region_ids'], source_depth)
    bounds = {}
    for tid, domain in dry.items():
        sources = select(domain)
        bounds[tid] = _measure(
            domain.vertices, model.probe, (sources, []), volume=True, depth=volume_depth
        )['union']
    total = sum(bounds.values(), _exact(0))
    return dict(
        component_id=component_id,
        by_dry_cell_nm3=bounds,
        **_precision(total, requested),
    )
