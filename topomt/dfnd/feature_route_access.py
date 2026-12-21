"""Evaluate finite transverse slabs at explicit intervals of one checked route."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import accumulate, pairwise

from topomt._ackredit import attributed

from ._channel_geometry import _clear_segment
from .core._homogeneous import homogeneous
from .core.probe_regions import along, dot, sub
from .core.region_volume import _root
from .feature_axial_throat import _interval_nm, _nm
from .feature_section_access import _read_section_access, _SectionAccess


def _length(vector):
    squared = dot(vector, vector)
    lo, hi = _root(squared)
    return (lo, lo) if lo**2 == squared else (lo, hi)


def _union_size(ranges):
    size = end = F(0)
    for lo, hi in sorted(ranges):
        if hi > end:
            size += hi - max(lo, end)
            end = hi
    return size


def _length_of_union(lengths, intervals):
    segments = defaultdict(list)
    for i, lo, hi in intervals:
        segments[i].append((lo, hi))
    fractions = {i: _union_size(bounds) for i, bounds in segments.items()}
    return _interval_nm(
        *(
            sum(
                (b[k] * fractions[i] for i, b in enumerate(lengths) if i in fractions),
                F(0),
            )
            for k in (0, 1)
        )
    )


def _arc(position, offset, length):
    return _interval_nm(
        *(a + position * b for a, b in zip(offset, length, strict=True))
    )


def _check_route(access, route):
    positions = [access.scaled(p) for p in route]
    locations = [access.locate(p) for p in positions]
    for i, hit in enumerate(locations):
        if hit['fit'] != 'free':
            return 'blocked_route_vertex', i, []
        if hit['component_id'] != access.parent['id']:
            return 'unassigned_route_vertex', i, []
    atlas = access.atlas
    radius = max(atlas.radii)
    for i, (a, b) in enumerate(pairwise(map(homogeneous, positions))):
        if not _clear_segment(atlas, a, b, radius):
            return 'blocked_route_segment', i, []
    endpoints = [
        sorted(
            {
                access.patch_opening[p]
                for p in hit['patch_ids']
                if p in access.patch_opening
            }
        )
        for hit in (locations[0], locations[-1])
    ]
    return None, None, endpoints


@attributed('component_analysis')
def _feature_route_access(topo, feature, route, intervals, backend, include_boundary):
    access = _SectionAccess(topo, feature, backend)
    segments = list(pairwise(route))
    if intervals is None:
        intervals = [(i, F(0), F(1)) for i in range(len(segments))]
    if any(i >= len(segments) for i, _, _ in intervals):
        raise ValueError('An interval refers to a segment outside the supplied route')
    reason, index, endpoints = _check_route(access, route)
    out = dict(
        **access.context,
        method='connected_route_access',
        route_nm=list(map(_nm, route)),
        endpoint_opening_ids=endpoints,
        intervals=[],
        status='unavailable' if reason else 'measured',
        reason=reason,
        failure_index=index,
        length_intervals=None,
    )
    if reason:
        return out

    directions = [sub(b, a) for a, b in segments]
    lengths = list(map(_length, directions))
    offsets = list(
        accumulate(
            lengths,
            lambda p, q: tuple(a + b for a, b in zip(p, q, strict=True)),
            initial=(F(0), F(0)),
        )
    )
    observed = defaultdict(list)
    for i, lo, hi in intervals:
        a, b = segments[i]
        caps = along(a, b, lo), along(a, b, hi)
        mid = along(a, b, (lo + hi) / 2)
        result = _read_section_access(
            access, mid, directions[i], caps, include_boundary
        )
        piece = result['pieces'].get(result['selected_piece_id'])
        row = dict(
            segment_index=i,
            segment_fraction=[str(lo), str(hi)],
            arc_start=_arc(lo, offsets[i], lengths[i]),
            arc_end=_arc(hi, offsets[i], lengths[i]),
            slab=result['slab'],
            normal=result['normal'],
            station_nm=result['position_nm'],
            status=result['status'],
            reason=result['reason'],
            piece_count=len(result['pieces']),
            unassigned_piece_count=result['unassigned_piece_count'],
            selected_piece_id=result['selected_piece_id'],
            caps_reached=piece['caps_reached'] if piece else [],
            openings=piece['openings'] if piece else {},
            unresolved_hull_points=piece['unresolved_hull_points'] if piece else 0,
        )
        if 'boundary' in result:
            row['boundary'] = result['boundary']
        out['intervals'].append(row)
        observed[result['status']].append((i, lo, hi))
    out['length_intervals'] = dict(
        route=_interval_nm(*offsets[-1]),
        sampled=_length_of_union(lengths, intervals),
        no_hull_access=_length_of_union(lengths, observed['no_hull_access']),
        reaches_hull=_length_of_union(lengths, observed['reaches_hull']),
        unresolved=_length_of_union(
            lengths, [*observed['unresolved'], *observed['unavailable']]
        ),
    )
    return out
