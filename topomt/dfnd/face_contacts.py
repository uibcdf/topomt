"""Read structural contacts and regional crossings on the same subdivision."""

from collections import defaultdict

from topomt._ackredit import attributed

from .core.dry_contacts import _area_squared, _pieces
from .core.mesh_seams import boundary_faces
from .core.probe_regions import ProbeAtlas
from .feature_depth import _openings, _parent
from .identity import _digest, component_key, result_key
from .mouth_profile import _crossing_kernel


def _check_owners(graph, query_key):
    """Do not interpret an incomplete patch table as a blocked polygon."""
    nodes, patches = graph['nodes'], graph['patches']
    members = {}
    for comp in graph['components']:
        if comp['component_key'] != component_key(
            query_key, 'wet', comp['support_key']
        ):
            raise ValueError('DFND component belongs to a different query')
        carriers = set()
        for rid in comp['region_ids']:
            if rid in members or not 0 <= rid < len(nodes):
                raise ValueError('Ambiguous DFND region owner')
            members[rid] = comp['id']
            carriers.add(nodes[rid]['tetrahedron_id'])
        if sorted(carriers) != comp['tetrahedron_ids']:
            raise ValueError('Inconsistent DFND component carriers')
    if len(members) != len(nodes):
        raise ValueError('Incomplete DFND region ownership')
    for rid, node in enumerate(nodes):
        if node['id'] != rid or node['component_id'] != members.get(rid):
            raise ValueError('Inconsistent DFND region owner')
        for pid in node['patch_ids']:
            if not 0 <= pid < len(patches) or rid not in patches[pid]['region_ids']:
                raise ValueError('Missing DFND patch incidence')


def _index_passages(graph):
    """Index by all incident (solid cell, source triangle) pairs.

    A seam patch on one original triangle can extend over several neighbors.
    Only the seam record identifies the crossing on a particular overlap.
    """
    nodes, patches = graph['nodes'], graph['patches']
    openings = {}
    for opening in graph['openings']:
        for pid in opening['patch_ids']:
            if pid in openings:
                raise ValueError('Repeated hull patch in DFND openings')
            openings[pid] = opening

    index = defaultdict(list)

    def add(record, pids, seam_id=None, opening=None):
        regions = record['region_ids']
        if len(regions) != (1 if opening else 2):
            raise ValueError('Inconsistent DFND passage incidence')
        owners = {nodes[r]['component_id'] for r in regions}
        if len(owners) != 1 or (opening and opening['component_id'] not in owners):
            raise ValueError('Inconsistent DFND passage owner')
        # Order the incidences by cell so both the ordinary and the crossed
        # case have region IDs in exactly the order of the polygon sides.
        side_pids = pids if seam_id is not None else pids * len(regions)
        sides = sorted(
            (nodes[r]['tetrahedron_id'], r, pid)
            for r, pid in zip(regions, side_pids, strict=True)
        )
        key = tuple((tid, tuple(patches[pid]['atom_indices'])) for tid, _, pid in sides)
        index[key].append(
            dict(
                component_id=owners.pop(),
                region_ids=[r for _, r, _ in sides],
                patch_ids=[pid for _, _, pid in sides] if seam_id is not None else pids,
                seam_id=seam_id,
                opening_id=opening['id'] if opening else None,
                mouth_id=None,
                witness_nm=list(record['witness_nm']),
            )
        )

    for pid, patch in enumerate(patches):
        opening = openings.pop(pid, None)
        if pid != patch['id'] or patch['on_hull'] != (opening is not None):
            raise ValueError('Inconsistent DFND face patch or opening')
        if any(
            not 0 <= r < len(nodes) or pid not in nodes[r]['patch_ids']
            for r in patch['region_ids']
        ):
            raise ValueError('Missing DFND patch incidence')
        if not patch.get('seam_ids'):
            add(patch, [pid], opening=opening)
    if openings:
        raise ValueError('Missing DFND hull patch')

    seen = defaultdict(list)
    for sid, seam in enumerate(graph['seams']):
        pids = seam['patch_ids']
        if sid != seam['id'] or len(pids) != 2:
            raise ValueError('Inconsistent DFND seam support')
        for pid, rid in zip(pids, seam['region_ids'], strict=True):
            if (
                not 0 <= pid < len(patches)
                or patches[pid]['on_hull']
                or patches[pid]['region_ids'] != [rid]
            ):
                raise ValueError('Inconsistent DFND seam patch')
            seen[pid].append(sid)
        add(seam, pids, sid)
    if any(p.get('seam_ids', []) != seen.get(p['id'], []) for p in patches):
        raise ValueError('Missing DFND seam incidence')
    return index


def _side(network, incidence):
    atoms = network.face_atom_keys_per_tet_face[incidence]
    return dict(
        tetrahedron_id=incidence[0],
        local_face_index=incidence[1],
        face_id=int(network.face_ids_per_tet_face[incidence]),
        atom_indices=sorted(int(network.atom_indices_map[v]) for v in atoms),
    )


def _solid_cells(network, atlas, graph):
    planes = defaultdict(list)
    cells = {}
    regions = defaultdict(list)
    for node in graph['nodes']:
        regions[node['tetrahedron_id']].append(node['id'])
    for tid, (vertices, cell) in enumerate(
        zip(network.tetra_atoms, graph['cells'], strict=True)
    ):
        faces = atlas.planes(tuple(sorted(map(int, vertices))))
        atoms = sorted(int(network.atom_indices_map[v]) for v in vertices)
        if (
            cell['tetrahedron_id'] != tid
            or atoms != cell['atom_indices']
            or (not faces) != (cell['rule'] == 'flat')
        ):
            raise ValueError('DFND contact support does not match the captured mesh')
        if cell['region_ids'] != regions.pop(tid, []) or (
            not faces and cell['region_ids']
        ):
            raise ValueError('Inconsistent DFND carrier support')
        if not faces:
            continue
        for face, plane in faces.items():
            planes[face].append(plane)
        cells[tid] = dict(
            atom_indices=atoms,
            region_ids=list(cell['region_ids']),
            state='wet' if cell['region_ids'] else 'dry',
        )
    if regions:
        raise ValueError('Unknown DFND carrier')
    return cells, boundary_faces(atlas, planes)


def _contact_pieces(network, probe, graph, component=None, openings=None):
    """Recover structural geometry on demand without repeating the probe search."""
    atlas = ProbeAtlas(network.atom_coords, network.atom_radii, probe)
    cells, (hull, overlaps) = _solid_cells(network, atlas, graph)
    free = _index_passages(graph)
    carriers = set(component['tetrahedron_ids']) if component else None
    pieces = {}
    permeable = defaultdict(set)
    included: set[int] = set()
    rows = _pieces(network, graph['cells'], hull, overlaps)
    for index, (left, right, polygon) in enumerate(rows):
        incidences = [left] if right is None else sorted([left, right])
        sides = [_side(network, side) for side in incidences]
        key = tuple((s['tetrahedron_id'], tuple(s['atom_indices'])) for s in sides)
        hits = free.pop(key, [])
        states = [cells[i]['state'] for i, _ in incidences]
        if hits:
            if 'dry' in states:
                raise ValueError('A dry DFND cell cannot own a passage')
            for side in sides:
                permeable[side['tetrahedron_id']].add(side['face_id'])
        if carriers is not None and all(i not in carriers for i, _ in incidences):
            continue
        included.update(i for i, _ in incidences)
        if polygon is None:
            polygon = tuple(
                atlas.xyz[i] for i in network.face_atom_keys_per_tet_face[left]
            )
        if _area_squared(polygon, atlas.scale) <= 0:
            raise ValueError('A DFND face contact requires positive area')
        kind = (
            states[0] + '_hull'
            if right is None
            else ('shore' if states[0] != states[1] else '_'.join(states))
        )
        selected = hits
        if component:
            selected = [hit for hit in hits if hit['component_id'] == component['id']]
            for hit in selected:
                if hit['opening_id'] is not None:
                    hit['mouth_id'] = openings[hit['opening_id']]['mouth_id']
        pieces[index] = dict(
            kind=kind,
            sides=sides,
            polygon_nm=[atlas.witnesses_nm(p) for p in polygon],
            blocked_support='complement' if hits else 'whole',
            n_passages=len(hits),
            passages=selected,
        )
    if free:
        raise ValueError('DFND passage has no matching structural contact')
    for i in included:
        faces = sorted(permeable[i])
        cells[i].update(
            permeable_face_ids=faces,
            face_class='open' if len(faces) == 4 else 'coast' if faces else 'sealed',
        )
    return {i: cells[i] for i in sorted(included)}, pieces


def _checked_graph(data):
    """Require the captured model, query and component membership to agree."""
    if data is None or not data.dfn.region_graph:
        raise ValueError('A captured DFND shared_faces result is required')
    network, query, graph = data.network, data.dfn.query, data.dfn.region_graph
    key = result_key({'substrate_key': network.substrate_key}, query.to_dict())
    if (
        query.connectivity_policy != 'shared_faces'
        or key != data.dfn.parameters['result_key']
    ):
        raise ValueError('Inconsistent DFND shared_faces query')
    _check_owners(graph, key)
    return graph, key


@attributed('component_analysis')
def _face_contacts(data, topo=None, feature=None):
    return _inventory(data, topo, feature)


def _inventory(data, topo, feature):
    """Reuse the same checked polygons and IDs across contact measurements."""
    graph, key = _checked_graph(data)
    network, query = data.network, data.dfn.query
    comp = openings = None
    if feature is not None:
        graph, comp = _parent(data, feature)
        _, boundary = _crossing_kernel(graph, comp)
        openings = _openings(topo, feature, graph, comp, boundary)
    cells, pieces = _contact_pieces(network, query.probe_radius, graph, comp, openings)
    result = dict(
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        result_key=key,
        structure_index=getattr(data.input_context, 'structure_index', None),
        length_unit='nm',
        probe_radius_nm=query.probe_radius,
        dry_adjacency=query.dry_adjacency,
        cells=cells,
        pieces=pieces,
        source_attribution=data.attribution,
    )
    if comp:
        result.update(
            feature_id=feature.feature_id,
            feature_type=feature.feature_type,
            component_id=comp['id'],
            component_key=comp['component_key'],
            region_ids=list(comp['region_ids']),
        )
    return result
