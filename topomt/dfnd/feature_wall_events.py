"""Read exact geometric wall events and nearby sampled section connectivity."""

from fractions import Fraction as F
from itertools import pairwise

from topomt._ackredit import attributed

from ._channel_geometry import _clear_segment
from .core._homogeneous import homogeneous
from .core.probe_regions import along, cross, dot
from .core.section_partition import _plane_polygon, integer_plane
from .core.separator_events import _separator_schedule
from .feature_layer_passage import _anchor_partition, _separator_gaps
from .feature_section_access import _SectionAccess


def _read_band(access, n, level, points, plane):
    atlas = access.atlas
    _, facets = access.hull
    support_plane = integer_plane(n, level * atlas.scale)
    polygon = _plane_polygon(facets, support_plane)
    section = atlas.polygon(polygon)
    anchors = [access.scaled(p) for p in points]
    labels = list(map(section.locate_free, anchors))
    m, offset = plane
    report = _separator_gaps(
        atlas, polygon, section, (m, offset * atlas.scale), anchors, labels
    )
    for gap in report['gaps']:
        hit = access.locate(access.scaled(tuple(map(F, gap['witness_nm']))))
        gap['region_ids'] = (
            hit['region_ids'] if hit['component_id'] == access.parent['id'] else []
        )
    return dict(
        height_nm=str(level),
        anchors_nm=[atlas.witnesses_nm(p) for p in anchors],
        anchor_groups=_anchor_partition(labels)['anchor_groups'],
        **report,
    )


def _read_separator(access, atoms, n, plane, tracks, lower, upper):
    atlas = access.atlas
    hull, facets = access.hull
    m, d = plane
    out = dict(
        normal=list(m),
        offset_nm=str(d),
        status='no_interior_separator',
        boundary_contacts={'lower': [], 'upper': []},
        bands=[],
        events=[],
    )
    try:
        section = _plane_polygon(facets, integer_plane(m, d * atlas.scale))
    except ValueError:
        return out
    polygon = tuple(tuple(F(v, atlas.scale) for v in p) for p in section)
    bounds = tuple((v, F(b, atlas.scale)) for v, b in hull)
    boundary, groups = _separator_schedule(
        atoms, polygon, bounds, plane, n, lower, upper
    )
    bands, adjacent = [], []
    limits = [(lower, lower), *((a, b) for a, b, _ in groups), (upper, upper)]
    for (_, low), (high, _) in pairwise(limits):
        if low >= high:
            adjacent.append(None)
            continue
        sample = (low + high) / 2
        t = (sample - lower) / (upper - lower)
        points = [along(a, b, t) for a, b in tracks]
        adjacent.append(len(bands))
        bands.append(_read_band(access, n, sample, points, plane))
    events = []
    for i, (low, high, levels) in enumerate(groups):
        order = 'unresolved' if len(levels) > 1 else 'isolated'
        if order == 'isolated' and len(levels[0]) > 1:
            order = 'coincident'
        events.append(
            dict(
                height_interval_nm=[str(max(lower, low)), str(min(upper, high))],
                order=order,
                contacts=[contact for group in levels for contact in group],
                before_band=adjacent[i],
                after_band=adjacent[i + 1],
            )
        )
    return dict(
        out,
        status='evaluated',
        boundary_contacts=boundary,
        bands=bands,
        events=events,
    )


def _wall_window(n, layers):
    if len(layers) != 2 or len(layers[0]) != len(layers[1]):
        raise ValueError('Provide two layers with matching anchor counts')
    start, end = layers
    lower, upper = dot(n, start[0]), dot(n, end[0])
    if lower >= upper:
        raise ValueError('The two layers must have increasing plane offsets')
    if any(dot(n, p) != lower for p in start) or any(dot(n, p) != upper for p in end):
        raise ValueError('All anchors in a layer must lie on the same plane')
    return lower, upper, list(zip(start, end, strict=True))


def _wall_track_problem(access, tracks):
    for track in tracks:
        for point in track:
            hit = access.locate(access.scaled(point))
            if (
                hit['fit'] != 'free'
                or hit['hull'] != 'interior'
                or hit['component_id'] != access.parent['id']
            ):
                return 'anchor_has_no_matching_parent'
    atlas = access.atlas
    radius = max(atlas.radii)
    if any(
        not _clear_segment(
            atlas, homogeneous(access.scaled(a)), homogeneous(access.scaled(b)), radius
        )
        for a, b in tracks
    ):
        return 'anchor_track_crosses_exclusion'
    return None


def _wall_atoms(access):
    atlas = access.atlas
    sources = access.data.network.atom_indices_map
    scale = atlas.scale
    return [
        (int(source), tuple(F(v, scale) for v in p), F(w, scale**2))
        for source, p, w in zip(sources, atlas.xyz, atlas.weights, strict=True)
    ]


@attributed('component_analysis')
def _feature_wall_events(topo, feature, normal, layers, separators, backend):
    n, _ = integer_plane(normal, F(0))
    lower, upper, tracks = _wall_window(n, layers)
    if not separators:
        raise ValueError('Provide at least one named separator')
    planes = {}
    for name, (point, direction) in separators.items():
        m, _ = integer_plane(direction, F(0))
        if not any(cross(n, m)):
            raise ValueError('A separator must be transverse to the layers')
        planes[name] = (m, dot(m, point))

    access = _SectionAccess(topo, feature, backend)
    out = dict(
        **access.context,
        method='separator_wall_events',
        normal=list(n),
        window_offsets_nm=[str(lower), str(upper)],
        separators={},
    )
    if reason := _wall_track_problem(access, tracks):
        return dict(out, status='unavailable', reason=reason)
    atoms = _wall_atoms(access)
    return dict(
        out,
        status='evaluated',
        reason=None,
        separators={
            name: _read_separator(access, atoms, n, plane, tracks, lower, upper)
            for name, plane in planes.items()
        },
    )
