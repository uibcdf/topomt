"""Replay local probe-body witnesses on the frozen strict passage models.

Each successful witness proves positive reach on one polygon from one
incident local region. The finite list of trial centers gives lower counts.
"""

from dataclasses import replace
from fractions import Fraction as F

from devtools.benchlab.catalog_topology import _received_model
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from devtools.reference_validator.verify.polytope import _cross, _dot


def _minus(a, b):
    return point([u - v for u, v in zip(a, b)])


def _nearest(center, polygon, triangle):
    """Project onto the actual convex contact, including a partial triangle."""
    a, b, c = triangle
    normal = _cross(_minus(b, a), _minus(c, a))
    t = _dot(normal, _minus(center, a)) / _dot(normal, normal)
    projection = point([u - t * n for u, n in zip(center, normal)])
    edges = [(a, b) for a, b in zip(polygon, polygon[1:] + polygon[:1]) if a != b]
    signs = [
        _dot(normal, _cross(_minus(b, a), _minus(projection, a))) for a, b in edges
    ]
    if min(signs) >= 0 or max(signs) <= 0:
        return projection
    return min(
        (_closest(center, a, b) for a, b in edges), key=lambda v: _squared(center, v)
    )


def _inward(x, vertices, k):
    """Give every vertex positive weight while staying close to x."""
    return point(
        [
            a + (sum(axis) / len(vertices) - a) / 2**k
            for a, axis in zip(x, zip(*vertices))
        ]
    )


def _trial(model, wet, dry, triangle, polygon, examples):
    local = replace(model, domain=wet)
    for sample in examples:
        x = point(list(map(F, sample['witness_nm'])))
        q = _nearest(x, polygon, triangle)
        if _squared(x, q) >= model.probe**2:
            continue
        # A port witness may lie on a carrier boundary. The full segment
        # keeps the perturbed center in the incident free region.
        for k in (8, 16, 32, 64, 128):
            center = _inward(x, wet.vertices, k)
            beach = _inward(q, polygon, k)
            beyond = _inward(beach, dry.vertices, k)
            if max(
                _squared(center, v) for v in (beach, beyond)
            ) < model.probe**2 and segment_is_free(local, x, center):
                return dict(
                    status='reached',
                    center_nm=center,
                    beach_nm=beach,
                    past_beach_nm=beyond,
                )
    return dict(status='unresolved')


def _check_received(model, data):
    """Bind the physical model and probe to the positive-area receipt."""
    received = _received_model(data, model.source_sha256)
    if (
        data.dfn.query.dry_adjacency != 'positive_area'
        or received.probe != model.probe
        or received.atoms != model.atoms
    ):
        raise ValueError('Expected the positive-area query on the received model')


def _shore_inputs(model, data):
    """Recover the actual polygons and carriers of a matched passage receipt."""
    _check_received(model, data)
    raw = data.raw
    graph = raw['region_graph']
    xyz = {a.source_id: a.center for a in model.atoms}

    def cell(i):
        return Tetrahedron(tuple(xyz[a] for a in graph['cells'][i]['atom_indices']))

    for row in raw['dry_interfaces']:
        if row['interface_kind'] != 'shore':
            continue
        j = row['neighbor_tetrahedron_id']
        wet, dry = cell(j), cell(row['tetrahedron_id'])
        triangle = [xyz[a] for a in row['atom_indices']]
        polygon = (
            [point(list(map(F, v))) for v in row['polygon_nm']]
            if 'polygon_nm' in row
            else triangle
        )
        yield row, wet, dry, triangle, polygon


def _local_reach(model, data):
    """Inspect all shore–region pairs from a matched passage receipt."""
    rows = []
    graph = data.raw['region_graph']
    for row, wet, dry, triangle, polygon in _shore_inputs(model, data):
        for i in row['target_region_ids']:
            node = graph['nodes'][i]
            examples = [
                node,
                *(graph['patches'][pid] for pid in node['patch_ids']),
                *(graph['seams'][sid] for sid in node.get('seam_ids', ())),
            ]
            witness = _trial(model, wet, dry, triangle, polygon, examples)
            rows.append(
                dict(witness, dry_interface_id=row['dry_interface_id'], region_id=i)
            )
    return rows
