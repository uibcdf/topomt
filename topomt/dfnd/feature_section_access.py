"""Find connected probe-center destinations in a finite section or slab."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cached_property

from topomt._ackredit import attributed

from ._anchor import _AnchorLookup, _coordinates_nm
from ._component_graph import _incidence
from .core._homogeneous import cartesian
from .core.probe_regions import dot, height
from .core.section_partition import (
    _cells,
    _hull,
    _plane_polygon,
    _Side,
    integer_plane,
    opposite,
    solid_clip,
)
from .face_contacts import _checked_graph
from .feature_depth import _openings, _parent
from .identity import _digest
from .region_graph import _probe_atlas


def _slab(normal, position, limits, atlas):
    lower, upper = sorted(limits, key=lambda p: dot(normal, p))
    lo, hi = dot(normal, lower), dot(normal, upper)
    if not lo < dot(normal, position) < hi:
        raise ValueError('Slab limits must lie on opposite sides of the station plane')
    bounds = (
        opposite(integer_plane(normal, lo * atlas.scale)),
        integer_plane(normal, hi * atlas.scale),
    )
    description = dict(
        lower_plane_point_nm=list(map(str, lower)),
        upper_plane_point_nm=list(map(str, upper)),
        thickness_squared_nm2=str((hi - lo) ** 2 / dot(normal, normal)),
    )
    return description, bounds


def _pieces(atlas, hull, position, normal, caps, keep_cells):
    if not caps:
        plane = integer_plane(normal, dot(normal, position))
        section = atlas.polygon(_plane_polygon(hull, plane))
        groups = defaultdict(list)
        for point, label in section.labels.items():
            groups[label].append(point)
        return (
            [sorted(groups[p]) for p in section.pieces],
            section.pieces.index(section.locate_free(position)),
            None,
        )

    for plane in caps:
        hull = solid_clip(hull, plane)
    cells = _cells(atlas, hull)
    saved = dict(cells) if keep_cells else None
    side = _Side(atlas, cells if saved is None else saved.items())
    return (
        [[cartesian(v) for v in group] for group in side.groups],
        side.locate(position),
        (side, saved) if saved is not None else None,
    )


def _record_piece(points, locate, hull, caps, parent, patch_to_opening, openings):
    representative = locate(points[0])
    row = dict(
        witness_nm=representative['anchor_nm'],
        witness_region_ids=representative['region_ids'],
        caps_reached=[],
        openings={},
        unresolved_hull_points=0,
    )
    for point in points:
        if not any(height(plane, point) == 0 for plane in hull):
            continue
        hit = locate(point)
        patches = patch_to_opening.keys() & set(hit['patch_ids'])
        if hit['component_id'] != parent or hit['hull'] != 'boundary' or not patches:
            row['unresolved_hull_points'] += 1
            continue
        by_opening = defaultdict(list)
        for pid in sorted(patches):
            by_opening[patch_to_opening[pid]].append(pid)
        for oid, ids in sorted(by_opening.items()):
            row['openings'].setdefault(
                oid,
                dict(
                    mouth_id=openings[oid]['mouth_id'],
                    witness_nm=hit['anchor_nm'],
                    witness_patch_ids=ids,
                ),
            )
    for name, plane in zip(('lower', 'upper'), caps):
        if any(height(plane, p) == 0 for p in points):
            row['caps_reached'].append(name)
    return row


class _SectionAccess:
    """Reuse the checked graph, exact hull and ownership across a route profile."""

    def __init__(self, topo, feature, backend):
        self.topo = topo
        self.feature = feature
        self.data = getattr(topo, 'dfnd', None)
        self.graph, key = _checked_graph(self.data)
        _, self.parent = _parent(self.data, feature)
        network, probe = self.data.network, self.data.dfn.query.probe_radius
        self.atlas = _probe_atlas(network, probe, backend)
        self._lookup = _AnchorLookup(self.data, self.graph, self.atlas)
        self._locations = {}
        self.context = dict(
            feature_id=feature.feature_id,
            feature_type=feature.feature_type,
            component_id=self.parent['id'],
            component_key=self.parent['component_key'],
            result_key=key,
            mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
            structure_index=getattr(self.data.input_context, 'structure_index', None),
            probe_radius_nm=probe,
            source_attribution=self.data.attribution,
        )

    def scaled(self, p):
        return tuple(v * self.atlas.scale for v in p)

    def locate(self, scaled):
        if scaled not in self._locations:
            point = tuple(F(v, self.atlas.scale) for v in scaled)
            self._locations[scaled] = self._lookup.locate(point)
        return self._locations[scaled]

    @cached_property
    def hull(self):
        return _hull(self.data.network, self.atlas)

    @cached_property
    def openings(self):
        _, _, boundary = _incidence(self.graph, self.parent)
        return _openings(self.topo, self.feature, self.graph, self.parent, boundary)

    @cached_property
    def patch_opening(self):
        return {p: i for i, o in self.openings.items() for p in o['patch_ids']}

    @cached_property
    def shores(self):
        from .slab_boundary import _shore_inventory

        return _shore_inventory(self.data, self.graph, self.parent, self.openings)


def _read_section_access(access, point, normal, slab_limits, include_boundary):
    if include_boundary and slab_limits is None:
        raise ValueError('Boundary areas require explicit slab limits')
    n = tuple(map(F, integer_plane(normal, F(0))[0]))
    atlas = access.atlas
    sl, caps = _slab(n, point, slab_limits, atlas) if slab_limits else (None, ())
    locate, parent = access.locate, access.parent
    p = access.scaled(point)
    station = locate(p)
    out = dict(
        **access.context,
        method='connected_section_access',
        position_nm=station['anchor_nm'],
        normal=list(map(int, n)),
        slab=sl,
        selected_piece_id=None,
        unassigned_piece_count=0,
        pieces={},
    )
    if (
        station['fit'] != 'free'
        or station['hull'] != 'interior'
        or station['component_id'] != parent['id']
    ):
        return dict(
            out, status='unavailable', reason='requires_free_interior_station_on_parent'
        )

    hull, facets = access.hull
    groups, selected, support = _pieces(atlas, facets, p, n, caps, include_boundary)
    for i, points in enumerate(groups):
        owner = locate(points[0])['component_id']
        if i == selected and owner not in (None, parent['id']):
            raise ArithmeticError(
                'The selected section piece crosses original wet owners'
            )
        if i != selected and owner != parent['id']:
            if owner is None:
                out['unassigned_piece_count'] += 1
            continue
        out['pieces'][i] = _record_piece(
            points,
            locate,
            hull,
            caps,
            parent['id'],
            access.patch_opening,
            access.openings,
        )
    piece = out['pieces'][selected]
    status, reason = 'no_hull_access', None
    if piece['openings']:
        status = 'reaches_hull'
    elif piece['unresolved_hull_points']:
        status, reason = 'unresolved', 'hull_opening_ownership_unresolved'
    if support is not None:
        from .slab_boundary import _slab_boundary

        side, cells = support
        out['boundary'] = _slab_boundary(
            access.data, access.shores, atlas, side, cells, caps, selected
        )
    return dict(out, status=status, reason=reason, selected_piece_id=selected)


@attributed('component_analysis')
def _feature_section_access(
    topo, feature, position, normal, slab_limits, backend, include_boundary=False
):
    return _read_section_access(
        _SectionAccess(topo, feature, backend),
        _coordinates_nm(position),
        normal,
        slab_limits,
        include_boundary,
    )
