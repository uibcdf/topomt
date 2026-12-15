"""Compare incident and other centers in a verified finite DFN component.

Each negative result is scoped to the supplied component's member regions.
The replay checks their connectivity and local partitions. It does not
rediscover omitted cells or openings of the entire mesh.
"""

from dataclasses import replace
from fractions import Fraction as F
from functools import lru_cache
from itertools import chain

from devtools.benchlab.shore_bounds import (
    _checked_local,
    _checked_shore,
    _combine,
    _gap_distance,
    _region_bound,
    _region_labels,
)
from devtools.benchlab.shore_reach import _inward, _shore_inputs
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.power_cells import _locate


def _anchor(row):
    return point(list(map(F, row['witness_nm'])))


def _verified_regions(model, graph):
    """Check each wet partition and the joins of each declared parent."""
    if len({p['id'] for p in graph['components']}) != len(graph['components']):
        raise ValueError('Duplicate component ID')
    nodes = graph['nodes']
    xyz = {a.source_id: a.center for a in model.atoms}
    regions = {}
    locations = {}
    for tid, cell in enumerate(graph['cells']):
        ids = cell['region_ids']
        if not ids:
            continue
        if cell['tetrahedron_id'] != tid:
            raise ValueError('Inconsistent wet cell ID')
        wet = Tetrahedron(tuple(xyz[a] for a in cell['atom_indices']))
        partition = _checked_local(model, wet)
        mapping, labels = _region_labels(partition, {i: _anchor(nodes[i]) for i in ids})
        full = replace(model, domain=wet)
        for i in ids:
            if (
                i in regions
                or nodes[i]['id'] != i
                or nodes[i]['tetrahedron_id'] != cell['tetrahedron_id']
            ):
                raise ValueError('Inconsistent source cell for wet region')
            regions[i] = full, partition[3], labels
            locations[i] = partition[:3], mapping
    if set(regions) != set(range(len(nodes))):
        raise ValueError('Missing wet region')

    links: dict[int, set[int]] = {i: set() for i in regions}
    for row in chain(graph['patches'], graph['seams']):
        if len(row['region_ids']) != 2:
            continue
        a, b = row['region_ids']
        x = _anchor(row)
        for i in (a, b):
            checked, owners = locations[i]
            if owners.get(_locate(*checked, x)['region_id']) != i:
                raise ValueError('Invalid region crossing witness')
        links[a].add(b)
        links[b].add(a)

    remaining = set(regions)
    for parent in graph['components']:
        ids = parent['region_ids']
        if not ids or len(set(ids)) != len(ids) or not remaining.issuperset(ids):
            raise ValueError('Invalid component membership')
        found = {ids[0]}
        todo = list(found)
        while todo:
            for j in links[todo.pop()] - found:
                found.add(j)
                todo.append(j)
        if found != set(ids) or any(
            nodes[i]['component_id'] != parent['id'] for i in ids
        ):
            raise ValueError('Expected one connected component per parent')
        remaining -= found
    if remaining:
        raise ValueError('Missing region owners')
    return regions


def _box(vertices):
    return tuple((min(axis), max(axis)) for axis in zip(*vertices))


def _lower2(a, b):
    """Squared box distance is a lower bound for the two convex supports."""
    return sum(max(0, u - y, x - v) ** 2 for (u, v), (x, y) in zip(a, b))


def _overlap(a, b, dry, probe):
    """Prove shared area and volume for two poses, or leave them open."""
    x, y = a['center_nm'], b['center_nm']
    q, r = a['beach_nm'], b['beach_nm']
    # Along this segment the difference of squared distances is affine.
    dq = _squared(x, q) - _squared(y, q)
    dr = _squared(x, r) - _squared(y, r)
    if dq <= 0 and dr <= 0:
        beach = r
    elif dq >= 0 and dr >= 0:
        beach = q
    else:
        beach = point([u + (v - u) * dq / (dq - dr) for u, v in zip(q, r)])
    if max(_squared(c, beach) for c in (x, y)) < probe**2:
        for k in (8, 16, 32, 64, 128):
            beyond = _inward(beach, dry.vertices, k)
            if max(_squared(c, beyond) for c in (x, y)) < probe**2:
                return dict(beach_nm=beach, past_beach_nm=beyond)
    return None


def _component_reach(model, data, *, interface_id=None, max_cuts=8):
    """Compare local and other carriers for each incident finite parent."""
    entries = [
        item
        for item in _shore_inputs(model, data)
        if interface_id is None or item[0]['dry_interface_id'] == interface_id
    ]
    if not entries:
        return
    graph = data.raw['region_graph']
    regions = _verified_regions(model, graph)
    boxes = {i: _box(full.domain.vertices) for i, (full, _, _) in regions.items()}
    wider = _gap_distance(model.probe)
    dry_lookup = lru_cache(maxsize=32)(_checked_local)
    for row, wet, dry, _, polygon in entries:
        triangle, normal = _checked_shore(
            model, wet, dry, polygon, max_cuts, dry_lookup
        )
        owners = row['target_region_ids']
        if (
            not owners
            or owners != graph['cells'][row['neighbor_tetrahedron_id']]['region_ids']
        ):
            raise ValueError('Missing local shore owners')
        box = _box(polygon)
        normals = [normal, tuple(-v for v in normal)]
        for parent in graph['components']:
            members = parent['region_ids']
            incident = [i for i in owners if i in members]
            if not incident:
                continue

            def bound(i):
                full, cells, labels = regions[i]
                result = _region_bound(
                    full,
                    dry,
                    polygon,
                    triangle,
                    [normal] if i in incident else normals,
                    cells,
                    labels,
                    i,
                    max_cuts,
                )
                return dict(result, region_id=i)

            local = _combine([bound(i) for i in incident])
            remote = []
            others = sorted(
                (_lower2(box, boxes[i]), i) for i in members if i not in incident
            )
            for lower, i in others:
                # The remaining boxes are at least this far from the polygon.
                if lower >= wider**2:
                    remote.append(dict(status='gap', distance_lower_nm=wider))
                    break
                result = bound(i)
                remote.append(result)
                if result['status'] == 'reached':
                    break
            other = _combine(remote) if remote else None
            overlap = None
            if other and other['status'] == local['status'] == 'reached':
                overlap = _overlap(local, other, dry, model.probe)
            yield dict(
                dry_interface_id=row['dry_interface_id'],
                component_id=parent['id'],
                local=local,
                remote=other,
                status=_combine([local, *remote])['status'],
                overlap=overlap,
            )
