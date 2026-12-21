"""Independently verify a blocked patch by slicing checked power-cell edges."""

from fractions import Fraction as F

from devtools.benchlab.slab_reference import interval_partition
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.polytope import _dot, _integer_coordinates
from devtools.reference_validator.verify.power_cells import _edge_clear, _parts


def _point(row):
    return point(tuple(map(F, row)))


def opening_correspondence(solver, data):
    """Match native opening witnesses to independently certified hull patches."""
    graph = data.dfn.region_graph
    anchors = {
        str(o['id']): _point(graph['patches'][o['patch_ids'][0]]['witness_nm'])
        for o in graph['openings']
    }
    located = solver.checker.query_anchors(anchors=anchors, pairs=[])['locations']
    mapping = {row['boundary_patch_id']: int(key) for key, row in located.items()}
    if (
        None in mapping
        or len(mapping) != len(anchors)
        or len(mapping) != solver.checker.result['n_boundary_patches']
    ):
        raise ValueError('Original openings lack independent correspondence')
    return mapping


def _locate(solver, groups, point_nm):
    q = _integer_coordinates(point_nm)
    (label,) = [
        i
        for i, (vertices, _) in enumerate(groups)
        if any(_edge_clear(q, v, solver.balls) for v in vertices)
    ]
    return label


def verify(solver, observed, openings):
    """Match complete clipped parts, portal edges and opening groups after a cut."""
    p, n = (_point(observed[k]) for k in ('position_nm', 'normal'))
    heights = [_dot(n, v) - _dot(n, p) for v in solver.vertices]
    cap = solver.cut(p, n)
    intervals = ((min(heights), F(0)), (F(0), max(heights)))
    planes = [
        interval_partition(solver, p, n, a, b, caps={F(0): cap}) for a, b in intervals
    ]
    offsets = (0, len(planes[0]))

    def incident(witness):
        return [
            _locate(solver, rows, witness) + offset
            for rows, offset in zip(planes, offsets, strict=True)
        ]

    edges = {i: incident(_point(row['witness_nm'])) for i, row in enumerate(cap.parts)}
    skip = cap.locate(p)
    parts = list(range(sum(map(len, planes))))
    remaining = _parts(parts, [tuple(link) for i, link in edges.items() if i != skip])
    parent = {
        i for group in remaining if set(group).intersection(edges[skip]) for i in group
    }
    expected = {i: pair for i, pair in edges.items() if set(pair) <= parent}

    observed_parts = {}
    physical_openings = {i: row[1] for i, row in enumerate(planes[0] + planes[1])}
    for pid, row in observed['parts'].items():
        side = int(row['side'] == 'positive')
        index = _locate(solver, planes[side], _point(row['witness_nm'])) + offsets[side]
        observed_parts[pid] = index
        if {openings[o] for o in physical_openings[index]} != set(row['opening_ids']):
            raise ArithmeticError(
                'A clipped part and its independent reference disagree on openings'
            )
    if sorted(observed_parts.values()) != sorted(parent):
        raise ArithmeticError('Different clipped component partitions')
    observed_edges = {
        cap.locate(_point(row['witness_nm'])): [
            observed_parts[i] for i in row['part_ids']
        ]
        for row in observed['portals'].values()
    }
    native_selected = observed['portals'][observed['selected_portal']]['witness_nm']
    if expected != observed_edges or cap.locate(_point(native_selected)) != skip:
        raise ArithmeticError('Different planar crossings or selected patch')
    expected_groups = sorted(group for group in remaining if set(group) <= parent)
    actual_groups = sorted(
        sorted(observed_parts[i] for i in row['part_ids'])
        for row in observed['remaining_components']
    )
    if expected_groups != actual_groups:
        raise ArithmeticError('Independent reference disagrees on the surviving path')
    return dict(
        parts=len(parent),
        portals=len(expected),
        surviving_components=len(remaining)
        - sum(not set(g).intersection(parent) for g in remaining),
    )
