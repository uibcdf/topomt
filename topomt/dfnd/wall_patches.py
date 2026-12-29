"""Connect positive-area spherical wall pieces through exposed arcs."""

from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.topography._face_contacts import _WallPiece

from ._anchor import _AnchorLookup
from .core._homogeneous import cartesian
from .core.beach import _nearest
from .core.probe_regions import Partition
from .core.region_volume import _facets
from .core.region_walls import _partition_walls
from .core.section_partition import _cells, _hull, _Side, solid_clip
from .wall_areas import _areas, _wall_support


def _pieces(atlas, site, faces, planes):
    """Keep separate free components even when one atom owns all of them."""
    local = _Side(atlas, [(site, faces)])
    vertices = {cartesian(v) for v in local.cells[site]}
    labels = {cartesian(v): k for v, k in local.labels.items()}
    cuts = [*planes, *(atlas.bisector(site, j) for j in atlas.sites if j != site)]
    facets = list(_facets(vertices, cuts))
    cell = site, vertices, facets, labels, ()
    areas = _partition_walls(atlas, [cell], range(len(local.groups)))
    return local.groups, labels, facets, areas


def _join_arcs(atlas, site, facets, labels, ids, pending, joins):
    """A shared facet needs both strict signs of power to carry an arc."""
    for (normal, _), polygon in facets:
        free = [v for v in polygon if labels.get(v) in ids]
        if not free:
            continue
        foot = _nearest(atlas.xyz[site], polygon, normal)
        if atlas.power(foot, site) >= 0:
            continue
        # On the common face each free vertex sees a nonzero arc toward
        # the blocked interior. Pair the same vertex on both sides, never
        # two different free sectors merely because they share a polygon.
        face = frozenset(polygon)
        for vertex in free:
            key = face, vertex
            piece = ids[labels[vertex]]
            if key in pending:
                joins.add((pending.pop(key), piece))
            else:
                pending[key] = piece


@attributed('component_analysis')
def _wall_patches(topo, feature, indices, source_id):
    data = getattr(topo, 'dfnd', None)
    if data is None:
        raise ValueError('Wall patches require a captured DFND result')
    key, mesh, atlas, link, clip, graph, comp, source = _wall_support(
        data, feature, topo
    )
    context = data.input_context
    if (
        context is None
        or topo.input_context is None
        or context.source_id != topo.input_context.source_id
        or (source_id is not None and source_id != context.source_id)
    ):
        raise ValueError('The wall selection requires the same source occurrence')
    local = {atom: i for i, atom in enumerate(source)}
    indices = tuple(sorted(local)) if indices is None else tuple(indices)
    if not set(indices).issubset(local):
        raise ValueError('Unknown source atom in wall selection')
    network = data.network
    lookup = _AnchorLookup(data, graph, atlas)
    pieces: dict[int, _WallPiece] = {}
    measures = {}
    pending: dict[tuple, int] = {}
    joins: set[tuple[int, int]] = set()
    planes, hull = _hull(network, atlas)
    if clip is not None:
        planes = (*planes, *clip)
        for constraint in clip:
            hull = solid_clip(hull, constraint)
    for i, faces in _cells(atlas, hull, sites=(local[a] for a in indices)):
        groups, labels, facets, areas = _pieces(atlas, i, faces, planes)
        ids = {}
        for k, group in enumerate(groups):
            if i not in areas[k]:
                continue
            point = cartesian(group[0])
            hit = lookup.locate(tuple(F(v, atlas.scale) for v in point))
            if hit['component_id'] is None:
                raise ArithmeticError('A wall piece has no unique wet owner')
            if hit['component_id'] != comp['id']:
                continue
            pid = ids[k] = len(pieces)
            pair = areas[k][i]
            factor = (F(network.atom_radii[i]) * atlas.scale / atlas.radii[i]) ** 2
            measures[pid] = pair, (pair[0] * factor, pair[1] * factor)
            pieces[pid] = dict(
                atom_index=source[i],
                free_witness_nm=atlas.witnesses_nm(point),
                **_areas([measures[pid]]),
            )
        _join_arcs(atlas, i, facets, labels, ids, pending, joins)

    partition = Partition(pieces)
    for a, b in sorted(joins):
        partition.join(a, b)
    patches = [
        dict(
            piece_ids=tuple(group),
            atom_indices=tuple(sorted({pieces[j]['atom_index'] for j in group})),
            **_areas(measures[j] for j in group),
        )
        for group in partition.groups()
    ]
    return dict(
        method='positive_arc_wall_patches',
        feature_id=feature.feature_id,
        feature_type=feature.feature_type,
        component_id=comp['id'],
        component_key=comp['component_key'],
        part_of=link,
        mesh_key=mesh,
        result_key=key,
        source_id=context.source_id,
        structure_index=context.structure_index,
        probe_radius=puw.quantity(data.dfn.query.probe_radius, 'nm'),
        selected_atom_indices=indices,
        pieces=pieces,
        joins=tuple(sorted(joins)),
        patches=patches,
        source_attribution=data.attribution,
        **_areas(measures.values()),
    )
