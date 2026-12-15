"""Bound local probe-body reach using independently checked power cells.

The proposed shore and local region anchors come from a strict query.
The reference reconstruction uses the atom model and the two tetrahedra.
All lengths are rational nm. No placement or bound changes the probe.
"""

from dataclasses import replace
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations

from devtools.benchlab.shore_reach import _inward, _minus, _nearest, _shore_inputs
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import decode_point, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    segment_is_free,
)
from devtools.reference_validator.verify.polytope import (
    _canonical,
    _cross,
    _dot,
    _vertices,
)
from devtools.reference_validator.verify.power_cells import (
    _check_with_geometry,
    _locate,
)


def _gap_distance(probe):
    """Enlarge only the search neighborhood while keeping the center set fixed."""
    return probe * F(65537, 65536)


def _checked_local(model, domain):
    """Discard only sites strictly dominated at every corner by one site."""
    rows = [
        tuple(
            _squared(x, a.center) - (a.radius + model.probe) ** 2
            for x in domain.vertices
        )
        for a in model.atoms
    ]
    # Differences of powers are affine. Keep ties on every stratum.
    kept = []
    best: list[tuple[F, ...]] = []
    for i in sorted(range(len(rows)), key=lambda i: sum(rows[i])):
        if any(all(a < b for a, b in zip(row, rows[i])) for row in best):
            continue
        kept.append(model.atoms[i])
        best.append(rows[i])
    local = replace(model, domain=domain, atoms=tuple(kept))
    proposal = topology_certificate(local)
    checked, cells = _check_with_geometry(local, proposal)
    return local, proposal, checked, cells


def _contact_plane(wet, dry, polygon):
    """Check a convex positive-area support inside the common face."""
    if (
        len(polygon) < 3
        or len(set(polygon)) != len(polygon)
        or any(not contains(wet, q) or not contains(dry, q) for q in polygon)
    ):
        raise ValueError('Invalid common polygon')
    a = polygon[0]
    for b, c in combinations(polygon[1:], 2):
        normal = _cross(_minus(b, a), _minus(c, a))
        if any(normal):
            break
    else:
        raise ValueError('Degenerate polygon')
    if any(_dot(normal, _minus(q, a)) for q in polygon):
        raise ValueError('Nonplanar polygon')
    for x, y in zip(polygon, polygon[1:] + polygon[:1]):
        if any(_dot(normal, _cross(_minus(y, x), _minus(q, x))) < 0 for q in polygon):
            raise ValueError('Expected an ordered convex polygon')
    heights = [_dot(normal, _minus(x, a)) for x in wet.vertices]
    if min(heights) < 0:
        normal = tuple(-v for v in normal)
    if any(_dot(normal, _minus(x, a)) < 0 for x in wet.vertices) or any(
        _dot(normal, _minus(x, a)) > 0 for x in dry.vertices
    ):
        raise ValueError('The polygon must separate the two cells')
    return (a, b, c), _canonical((*normal, F()))[:3]


def _outer_plane(polygon, normal, distance):
    """Contain the entire Euclidean offset, rounding the support outwards."""
    support = max(_dot(normal, q) for q in polygon)
    norm = _sqrt(F(_dot(normal, normal)), 80).upper
    return _canonical((*normal, support + distance * norm))


def _placement(model, wet, dry, polygon, x, q):
    # A remote cell may not contain q. In that case choose the vertex
    # giving the steepest first-order decrease along a feasible segment.
    target = q
    if not contains(wet, q):
        radial = _minus(x, q)
        target = min(wet.vertices, key=lambda v: _dot(radial, v))
    for k in (8, 16, 32, 64, 128):
        center = _inward(_inward(x, [target], k), wet.vertices, 2 * k)
        beach = _inward(q, polygon, 2 * k)
        beyond = _inward(beach, dry.vertices, 2 * k)
        if max(
            _squared(center, v) for v in (beach, beyond)
        ) < model.probe**2 and segment_is_free(model, x, center):
            return dict(
                status='reached', center_nm=center, beach_nm=beach, past_beach_nm=beyond
            )
    return None


def _root(cell, atom, x):
    """Move radially outward inside the original power cell to a free vertex."""
    radial = _minus(x, atom.center)
    return max(cell['vertices'], key=lambda v: _dot(radial, v))


def _limit(cell, atom, x, labels, region):
    """Approach a blocked vertex from within its power cell, including ties."""
    for i in cell['free_vertices']:
        v = cell['vertices'][i]
        if labels[v] == region and _dot(_minus(x, atom.center), _minus(v, x)) >= 0:
            return dict(limit_nm=x, approach_nm=v)
    return None


def _inspect_cell(
    model, dry, polygon, triangle, initial, cell, atom, labels, region, max_cuts
):
    """Separate spurious corners until a placement, exclusion or budget stop."""
    radius2 = (atom.radius + model.probe) ** 2
    normals = list(initial)
    for step in range(max_cuts + 1):
        planes = tuple(_outer_plane(polygon, n, model.probe) for n in normals)
        vertices = _vertices(cell['support_planes'] + planes, HullLimits())
        outside = []
        limit = None
        for x in vertices:
            power = _squared(x, atom.center) - radius2
            if power < 0:
                continue
            if power > 0 and labels[_root(cell, atom, x)] != region:
                continue
            q = _nearest(x, polygon, triangle)
            distance2 = _squared(x, q)
            if power == 0:
                if distance2 == model.probe**2 and limit is None:
                    limit = _limit(cell, atom, x, labels, region)
                continue
            witness = _placement(model, model.domain, dry, polygon, x, q)
            if witness is not None:
                return witness
            outside.append((distance2, x, q))
        if not outside:
            if limit:
                return dict(status='threshold', distance_lower_nm=model.probe, **limit)
            # A second exclusion with a wider offset certifies an actual gap.
            wider = _gap_distance(model.probe)
            planes = tuple(_outer_plane(polygon, n, wider) for n in normals)
            enlarged = _vertices(cell['support_planes'] + planes, HullLimits())
            if all(
                _squared(x, atom.center) <= radius2
                or labels[_root(cell, atom, x)] != region
                for x in enlarged
            ):
                return dict(status='gap', distance_lower_nm=wider)
            return dict(status='excluded', distance_lower_nm=model.probe)
        if step == max_cuts:
            break
        # Round only the direction. Compute the support again for that direction.
        _, x, q = max(outside)
        direction = _minus(x, q)
        scale = max(map(abs, direction))
        n = tuple(round(v * 2**32 / scale) for v in direction)
        if n in normals:
            break
        normals.append(n)
    return dict(status='unresolved')


def _region_labels(partition, witnesses):
    """Match the complete local partition to the supplied region anchors."""
    local, cert, checked, _ = partition
    mapping = {
        _locate(local, cert, checked, x)['region_id']: key
        for key, x in witnesses.items()
    }
    if (
        not witnesses
        or len(mapping) != len(witnesses)
        or set(mapping) != {r['region_id'] for r in checked['regions']}
    ):
        raise ValueError(
            'Require a bijection between anchors and checked local regions'
        )
    labels = {
        decode_point(checked['nodes'][i]): mapping[r['region_id']]
        for r in checked['regions']
        for i in r['node_ids']
    }
    return mapping, labels


def _combine(parts):
    """One witness suffices. Exclusion requires every relevant part."""
    order = ['reached', 'unresolved', 'threshold', 'excluded', 'gap']
    return min(parts, key=lambda r: order.index(r['status']))


def _region_bound(model, dry, polygon, triangle, normals, cells, labels, key, max_cuts):
    """Bound one region in a checked source cell against the given polygon."""
    atoms = {a.source_id: a for a in model.atoms}
    parts = []
    for cell in cells:
        if not any(labels[cell['vertices'][i]] == key for i in cell['free_vertices']):
            continue
        part = _inspect_cell(
            model,
            dry,
            polygon,
            triangle,
            normals,
            cell,
            atoms[cell['atom_id']],
            labels,
            key,
            max_cuts,
        )
        if part['status'] == 'reached':
            return part
        parts.append(part)
    return _combine(parts)


def _checked_shore(model, wet, dry, polygon, max_cuts, lookup):
    if model.probe <= 0 or type(max_cuts) is not int or not 0 <= max_cuts <= 16:
        raise ValueError('Expected positive radius and 0 to 16 refinement cuts')
    triangle, normal = _contact_plane(wet, dry, polygon)
    if lookup(model, dry)[2]['n_components']:
        raise ValueError('The proposed dry neighbor admits a center')
    return triangle, normal


def _bound_shore(
    model, wet, dry, polygon, witnesses, *, max_cuts=8, lookup=_checked_local
):
    """Decide strict reach separately for each local wet owner of one polygon."""
    triangle, normal = _checked_shore(model, wet, dry, polygon, max_cuts, lookup)
    partition = lookup(model, wet)
    _, labels = _region_labels(partition, witnesses)
    full = replace(model, domain=wet)
    return {
        key: _region_bound(
            full, dry, polygon, triangle, [normal], partition[3], labels, key, max_cuts
        )
        for key in witnesses
    }


def _bounded_reach(model, data, *, interface_id=None, max_cuts=8):
    """Yield a reference decision for each (shore, incident region) pair."""
    graph = data.raw['region_graph']
    # Reuse only the local partitions within this one replay.
    lookup = lru_cache(maxsize=64)(_checked_local)
    for row, wet, dry, _, polygon in _shore_inputs(model, data):
        if interface_id is not None and row['dry_interface_id'] != interface_id:
            continue
        owners = row['target_region_ids']
        cell = graph['cells'][row['neighbor_tetrahedron_id']]
        if owners != cell['region_ids'] or len(set(owners)) != len(owners):
            raise ValueError('Expected all incident region IDs once')
        witnesses = {
            i: point(list(map(F, graph['nodes'][i]['witness_nm']))) for i in owners
        }
        bounds = _bound_shore(
            model, wet, dry, polygon, witnesses, max_cuts=max_cuts, lookup=lookup
        )
        for i, bound in bounds.items():
            yield dict(bound, dry_interface_id=row['dry_interface_id'], region_id=i)
