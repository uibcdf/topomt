"""Relate captured nearest-opening distances to registered DFND features."""

from topomt._ackredit import attributed

from ._component_graph import _distances
from .mouth_profile import _crossing_kernel


def _parent(data, feature):
    graph = data.dfn.region_graph
    key = getattr(feature, 'component_key', None)
    if not graph or not key or feature.source != 'dfnd' or feature.source_id != key:
        raise ValueError('Expected a registered DFND shared_faces parent feature')
    candidates = [c for c in graph['components'] if c['component_key'] == key]
    if len(candidates) != 1:
        raise ValueError('No unique strict DFND parent in this result')
    (comp,) = candidates
    parent = data.dfn.components.get(f'WET-{comp["id"]}')
    if (
        parent is None
        or parent.component_key != key
        or (parent.classification or {}).get('name') != feature.feature_type
        or getattr(feature, 'carrier_support_key', None) != comp['carrier_support_key']
        or getattr(feature, 'region_ids', None) != comp['region_ids']
    ):
        raise ValueError('Feature does not match the registered strict DFND support')
    return graph, comp


def _openings(topo, feature, graph, comp, boundary):
    records = {}
    by_key = {}
    for opening in graph['openings']:
        if opening['component_id'] != comp['id']:
            continue
        oid, link = opening['id'], opening['external_link_key']
        if oid in records or link in by_key or not boundary[oid]:
            raise ValueError('Ambiguous or empty strict DFND opening')
        by_key[link] = oid
        atoms = {
            i for p in opening['patch_ids'] for i in graph['patches'][p]['atom_indices']
        }
        records[oid] = dict(
            mouth_id=None,
            patch_ids=list(opening['patch_ids']),
            atom_indices=sorted(atoms),
            region_ids=sorted(boundary[oid]),
        )

    if feature is None:
        # A reporting filter can hide the parent and all its mouth children.
        return records

    # A neutral percolating feature retains physical hull openings even
    # though this catalogue does not register them as Mouth children.
    requested = feature.feature_type in ('channel', 'pocket')
    for child in topo.children_of(feature.feature_id):
        if child.feature_type != 'mouth':
            continue
        link = getattr(child, 'external_link_key', None)
        if (
            not requested
            or link not in by_key
            or child.source != 'dfnd'
            or child.source_id != link
            or getattr(child, 'parent_component_key', None) != comp['component_key']
            or topo.parents_of(child.feature_id) != {feature}
        ):
            raise ValueError('Registered mouth does not match this DFND parent')
        row = records[by_key.pop(link)]
        if (
            getattr(child, 'patch_ids', None) != row['patch_ids']
            or child.atom_indices is None
            or sorted(child.atom_indices) != row['atom_indices']
        ):
            raise ValueError('Registered mouth has inconsistent opening support')
        row['mouth_id'] = child.feature_id
    if requested and by_key:
        raise ValueError('Each strict opening requires its registered mouth')
    return records


@attributed('component_analysis')
def _feature_depth(topo, feature):
    data = getattr(topo, 'dfnd', None)
    if data is None:
        raise ValueError('A captured DFND shared_faces result is required')
    graph, comp = _parent(data, feature)
    neighbors, boundary = _crossing_kernel(graph, comp)
    openings = _openings(topo, feature, graph, comp, boundary)
    seeds = {rid for incident in boundary.values() for rid in incident}
    # One multi-source traversal. Avoid building the cumulative bottom-up
    # tree or solving a first-passage problem just to measure depth.
    depths = _distances(neighbors, seeds)
    if openings and depths.keys() != neighbors.keys():
        raise ValueError('Inaccessible opening in an open strict DFND component')
    maximum = max(depths.values(), default=None)
    regions = {}
    for rid in comp['region_ids']:
        node = graph['nodes'][rid]
        regions[rid] = dict(
            tetrahedron_id=node['tetrahedron_id'],
            witness_nm=list(node['witness_nm']),
            depth_hops=depths.get(rid),
        )
    return dict(
        feature_id=feature.feature_id,
        feature_type=feature.feature_type,
        component_id=comp['id'],
        component_key=comp['component_key'],
        result_key=data.dfn.parameters['result_key'],
        structure_index=getattr(data.input_context, 'structure_index', None),
        length_unit='nm',
        probe_radius_nm=data.dfn.query.probe_radius,
        distance_unit='interior_crossings',
        status='open' if openings else 'enclosed',
        openings=openings,
        regions=regions,
        max_depth_hops=maximum,
        deepest_region_ids=sorted(i for i, d in depths.items() if d == maximum),
        source_attribution=data.attribution,
    )
