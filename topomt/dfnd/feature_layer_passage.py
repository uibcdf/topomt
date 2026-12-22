"""Compare parallel probe-center sections with capped finite volumes."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import pairwise

from topomt._ackredit import attributed

from ._component_graph import _distances, _incidence
from .core.probe_regions import along, cross, dot, height
from .core.section_partition import (
    _cells,
    _plane_polygon,
    _Side,
    integer_plane,
    opposite,
    solid_clip,
)
from .feature_section_access import _SectionAccess
from .point_passage import _adjacency, _path


def _anchor_partition(labels):
    groups = defaultdict(list)
    for index, label in enumerate(labels):
        groups[label].append(index)
    return dict(
        status='connected' if len(groups) == 1 else 'separate',
        anchor_groups=list(groups.values()),
    )


def _separator_chord(polygon, plane):
    at = {p: height(plane, p) for p in polygon}
    if min(at.values()) >= 0 or max(at.values()) <= 0:
        return None
    cut = {p for p, level in at.items() if level == 0}
    for a, b in pairwise(polygon + polygon[:1]):
        if at[a] * at[b] < 0:
            cut.add(along(a, b, at[a] / (at[a] - at[b])))
    return min(cut), max(cut)


def _separator_gaps(atlas, polygon, support, plane, anchors, labels):
    segment = _separator_chord(polygon, plane)
    if segment is None:
        return dict(status='no_interior_chord', gaps=[])
    gaps = []
    for p in atlas.polygon(segment).pieces:
        label = support.locate_free(p)
        indices = [i for i, own in enumerate(labels) if own == label]
        sides = [height(plane, anchors[i]) for i in indices]
        gaps.append(
            dict(
                witness_nm=atlas.witnesses_nm(p),
                anchor_indices=indices,
                connects_opposite_anchors=bool(sides and min(sides) < 0 < max(sides)),
            )
        )
    return dict(status='intersects', gaps=gaps)


def _interior_routes(neighbors, anchors, groups):
    start = groups[0][0]
    distance = _distances(neighbors, set(anchors[start]['region_ids']))
    routes = []
    for other in groups[1:]:
        end = other[0]
        route = _path(neighbors, distance, set(anchors[end]['region_ids']))
        if route is None:
            raise ArithmeticError(
                'The anchors disagree with the captured finite component'
            )
        routes.append(dict(start_anchor=start, end_anchor=end, route=route))
    return routes


@attributed('component_analysis')
def _feature_layer_passage(
    topo, feature, normal, layers, lower_plane, separators, backend
):
    n, _ = integer_plane(normal, F(0))
    offsets = [dot(n, points[0]) for points in layers]
    lower = dot(n, lower_plane) if lower_plane is not None else None
    for points, level in zip(layers, offsets, strict=True):
        if any(dot(n, p) != level for p in points[1:]):
            raise ValueError('All anchors in a layer must lie on the same plane')
        if lower is not None and lower >= level:
            raise ValueError('The lower plane must lie strictly below every layer')

    access = _SectionAccess(topo, feature, backend)
    atlas = access.atlas
    planes = {}
    for name, (point, direction) in separators.items():
        m, _ = integer_plane(direction, F(0))
        if not any(cross(n, m)):
            raise ValueError('A separator must be transverse to the layers')
        planes[name] = (m, dot(m, point))

    @cache
    def lower_cells(offset):
        # Clip the hull first, then reuse its power cells for every upper limit.
        _, facets = access.hull
        bound = opposite(integer_plane(n, offset * atlas.scale))
        return list(_cells(atlas, solid_clip(facets, bound)))

    def section_at(level):
        _, facets = access.hull
        plane = integer_plane(n, level * atlas.scale)
        polygon = _plane_polygon(facets, plane)
        return polygon, atlas.polygon(polygon)

    def volume_at(level, offset):
        plane = integer_plane(n, level * atlas.scale)
        clipped = (
            (site, part)
            for site, cell in lower_cells(offset)
            if (part := solid_clip(cell, plane))
        )
        return _Side(atlas, clipped)

    @cache
    def neighbors():
        adjacency, edges, _ = _incidence(access.graph, access.parent)
        return _adjacency(adjacency, edges.values())

    rows = []
    for points, level in zip(layers, offsets, strict=True):
        scaled = [access.scaled(p) for p in points]
        hits = [access.locate(p) for p in scaled]
        anchors = [
            dict(
                position_nm=hit['anchor_nm'],
                fit=hit['fit'],
                hull=hit['hull'],
                component_id=hit['component_id'],
                region_ids=hit['region_ids'],
                reason=hit.get('reason'),
            )
            for hit in hits
        ]
        section = dict(status='unavailable', anchor_groups=[])
        volume = (
            dict(status='unavailable', anchor_groups=[]) if lower is not None else None
        )
        routes = []
        gaps = {name: dict(status='unavailable', gaps=[]) for name in planes}
        if all(
            a['fit'] == 'free'
            and a['hull'] == 'interior'
            and a['component_id'] == access.parent['id']
            for a in anchors
        ):
            polygon, support = section_at(level)
            labels = list(map(support.locate_free, scaled))
            section = _anchor_partition(labels)
            gaps = {
                name: _separator_gaps(
                    atlas, polygon, support, (m, offset * atlas.scale), scaled, labels
                )
                for name, (m, offset) in planes.items()
            }
            if lower is not None:
                volume = _anchor_partition(map(volume_at(level, lower).locate, scaled))
            if section['status'] == 'separate':
                routes = _interior_routes(
                    neighbors(), anchors, section['anchor_groups']
                )
        rows.append(
            dict(
                plane_offset_nm=str(level),
                anchors=anchors,
                section=section,
                capped_volume=volume,
                interior_routes=routes,
                separators=gaps,
            )
        )
    return dict(
        **access.context,
        method='finite_layer_passage',
        normal=list(n),
        lower_plane_offset_nm=str(lower) if lower is not None else None,
        openings=access.openings,
        separators={
            name: dict(normal=list(m), offset_nm=str(offset))
            for name, (m, offset) in planes.items()
        },
        layers=rows,
    )
