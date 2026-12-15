"""Assemble the finite strict probe-center network across shared Delaunay faces."""

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from time import perf_counter

from .core._native_clipping import _load_installed_extension, _NativeProbeAtlas
from .core.mesh_seams import boundary_faces
from .core.probe_regions import Partition, ProbeAtlas
from .identity import region_support_key, support_key


def _region_supports(cells, nodes, patches):
    """Use atom-defined exits for split regions when these identify one sibling."""
    for cell in cells:
        ids = cell['region_ids']
        atoms = cell['atom_indices']
        exits = {
            i: tuple(
                sorted(
                    tuple(patches[pid]['atom_indices']) for pid in nodes[i]['patch_ids']
                )
            )
            for i in ids
        }
        multiplicity = Counter(exits.values())
        for i in ids:
            if len(ids) == 1:
                basis, key = 'tetrahedron', support_key([atoms])
            elif multiplicity[exits[i]] == 1:
                basis, key = 'face_incidence', region_support_key((atoms, exits[i]))
            else:
                # Symmetric siblings can have identical exits. This static
                # disambiguator makes no claim of correspondence after motion.
                basis = 'frame_witness'
                key = region_support_key((atoms, exits[i], nodes[i]['witness_nm']))
            nodes[i].update(support_basis=basis, support_key=key)


def _cell_partitions(atlas, tetrahedra):
    """Return complete local incidences in mesh order, before global assembly."""
    for row in tetrahedra:
        ids = tuple(sorted(map(int, row)))
        planes = atlas.planes(ids)
        rule, pieces = atlas.regions(ids, planes) if planes else ('flat', [])
        yield ids, planes, rule, pieces


def _shared_partitions(
    atlas, tetrahedra, *, build_batch=None, pool=None, batch_size=128, stats=None
):
    """Plan a bounded batch, build each requested support once, then emit mesh order."""
    if batch_size < 1:
        raise ValueError('batch_size must be positive')
    for start in range(0, len(tetrahedra), batch_size):
        plans, needed = [], {}
        for row in tetrahedra[start : start + batch_size]:
            ids = tuple(sorted(map(int, row)))
            planes = atlas.planes(ids)
            plan = atlas.region_plan(ids, planes) if planes else ('flat', None, ())
            rule, _, visible = plan
            plans.append((ids, planes, plan))
            if rule in ('flat', 'power_bound'):
                continue
            needed.update((f, None) for f in planes if f not in atlas.supports)
            if rule == 'spatial':
                needed[ids] = None
            for a, b in combinations(visible, 2):
                edge = tuple(sorted(set(a) & set(b)))
                if edge not in atlas.supports:
                    needed[edge] = None
        tick = perf_counter() if stats is not None else 0
        built = (
            {key: atlas._build(key) for key in needed}
            if build_batch is None
            else build_batch(atlas, needed, pool)
        )
        if stats is not None:
            stats['support_batch_seconds'] += perf_counter() - tick
            stats['boundary_calls'].update(k for k in needed if len(k) < 4)
        # Boundary supports can be requested in a later batch or on the hull.
        # An interior belongs to one tetrahedron and dies with this batch.
        atlas.supports.update((key, s) for key, s in built.items() if len(key) < 4)
        for ids, planes, plan in plans:
            rule, pieces = (
                atlas.resolve_plan(ids, planes, plan, built.get(ids))
                if planes
                else ('flat', [])
            )
            yield ids, planes, rule, pieces


def _probe_atlas(network, probe, backend, workers=1):
    """Select the exact support implementation on the received atomic model."""
    if backend not in ('auto', 'python', 'rust'):
        raise ValueError("backend must be 'auto', 'python', or 'rust'")
    extension = _load_installed_extension() if backend != 'python' else None
    geometry = (network.atom_coords, network.atom_radii, probe)
    if extension is None:
        if backend == 'rust':
            raise ImportError(
                'backend="rust" requires an installed topomt-dfnd-rust wheel'
            )
        if workers != 1:
            raise ValueError('Multiple workers require the Rust backend')
        return ProbeAtlas(*geometry)
    return _NativeProbeAtlas(*geometry, extension)


def build_region_graph(
    network, probe, *, backend='python', workers=1, dry_contacts=None
):
    """Build recoverable local regions, shared face patches and whole-hull openings."""
    atlas = _probe_atlas(network, probe, backend, workers)
    if workers == 1:
        return _build_region_graph(
            network, atlas, _cell_partitions(atlas, network.tetra_atoms), dry_contacts
        )
    with ThreadPoolExecutor(max_workers=workers) as pool:
        partitions = _shared_partitions(
            atlas,
            network.tetra_atoms,
            build_batch=_NativeProbeAtlas._build_batch,
            pool=pool,
        )
        return _build_region_graph(network, atlas, partitions, dry_contacts)


def _build_region_graph(network, atlas, partitions, dry_contacts=None):
    atom_map = network.atom_indices_map

    def source(ids):
        return sorted(int(atom_map[i]) for i in ids)

    cells, nodes = [], []
    face_planes, patch_nodes = defaultdict(list), defaultdict(list)
    rules = Counter()
    for tid, (ids, planes, rule, pieces) in enumerate(partitions):
        for face, plane in planes.items():
            face_planes[face].append(plane)
        rules[rule] += 1
        local_ids = []
        for witness, ports in sorted(pieces):
            node = len(nodes)
            local_ids.append(node)
            nodes.append(
                dict(
                    id=node,
                    tetrahedron_id=tid,
                    witness_nm=atlas.witnesses_nm(witness),
                    patch_ids=[],
                )
            )
            for port in ports:
                patch_nodes[port].append(node)
        cells.append(
            dict(
                tetrahedron_id=tid,
                atom_indices=source(ids),
                rule=rule,
                region_ids=local_ids,
            )
        )

    hull, overlap_polygons = boundary_faces(atlas, face_planes)
    if dry_contacts is not None:
        # Keep blocked pieces before filtering for center clearance.
        dry_contacts.collect(network, atlas, cells, hull, overlap_polygons)
    hull_set = set(hull)
    connected = Partition(range(len(nodes)))
    patches, patch_ids = [], {}
    for (face, point), incident in sorted(patch_nodes.items()):
        if len(incident) != len(face_planes[face]) or len(set(incident)) != len(
            incident
        ):
            raise ValueError(f'Inconsistent strict incidence at face {face}')
        pid = len(patches)
        patch_ids[face, point] = pid
        patches.append(
            dict(
                id=pid,
                atom_indices=source(face),
                witness_nm=atlas.witnesses_nm(point),
                region_ids=incident,
                on_hull=face in hull_set,
            )
        )
        for node in incident:
            nodes[node]['patch_ids'].append(pid)
        if len(incident) == 2:
            connected.join(*incident)

    free_faces = {face for face, _ in patch_nodes}
    seams = []
    for a, b, polygon in overlap_polygons:
        if a not in free_faces or b not in free_faces:
            continue
        for p in atlas.polygon(polygon).pieces:
            sides = [patch_ids[f, atlas.support(f).locate_free(p)] for f in (a, b)]
            members = [patches[pid]['region_ids'][0] for pid in sides]
            connected.join(*members)
            sid = len(seams)
            seams.append(
                dict(
                    id=sid,
                    region_ids=members,
                    patch_ids=sides,
                    witness_nm=atlas.witnesses_nm(p),
                )
            )
            for node in members:
                nodes[node].setdefault('seam_ids', []).append(sid)
            for pid in sides:
                patches[pid].setdefault('seam_ids', []).append(sid)
    for patch in patches:
        if (
            not patch['on_hull']
            and len(patch['region_ids']) == 1
            and not patch.get('seam_ids')
        ):
            raise ValueError(
                'A strictly free internal face patch has no incident neighbor'
            )

    # Boundary connectivity lives on the hull. Keep the finite volume graph
    # separate so an excursion through the exterior never joins two passages.
    opening_sets = Partition(p['id'] for p in patches if p['on_hull'])
    hull_edges = defaultdict(list)
    for face in hull:
        for edge in combinations(face, 2):
            hull_edges[edge].append(face)
    for edge, faces in hull_edges.items():
        if len(faces) != 2:
            raise ValueError(f'Strict DFND requires a conforming hull at edge {edge}')
        a, b = faces
        if a not in free_faces or b not in free_faces:
            continue  # A free edge point would have a free neighborhood on both faces.
        for point in atlas.support(edge).pieces:
            opening_sets.join(
                patch_ids[a, atlas.support(a).locate_free(point)],
                patch_ids[b, atlas.support(b).locate_free(point)],
            )

    _region_supports(cells, nodes, patches)
    components = []
    for group in connected.groups():
        members = sorted(group)
        carriers = sorted({nodes[i]['tetrahedron_id'] for i in members})
        carrier_key = support_key([cells[i]['atom_indices'] for i in carriers])
        if all(nodes[i]['support_basis'] == 'tetrahedron' for i in members):
            key = carrier_key
        else:
            key = region_support_key(sorted(nodes[i]['support_key'] for i in members))
        components.append(
            dict(
                region_ids=members,
                tetrahedron_ids=carriers,
                opening_ids=[],
                carrier_support_key=carrier_key,
                support_key=key,
            )
        )
    components.sort(key=lambda c: (-len(c['region_ids']), c['support_key']))
    for cid, component in enumerate(components, start=1):
        component['id'] = cid
        for i in component['region_ids']:
            nodes[i]['component_id'] = cid

    openings = []
    for parts in sorted(sorted(g) for g in opening_sets.groups()):
        owners = {
            nodes[i]['component_id']
            for pid in parts
            for i in patches[pid]['region_ids']
        }
        if len(owners) != 1:
            raise ValueError(
                'A connected strict hull opening has more than one finite component'
            )
        cid = owners.pop()
        oid = len(openings) + 1
        components[cid - 1]['opening_ids'].append(oid)
        openings.append(dict(id=oid, component_id=cid, patch_ids=parts))
    return {
        'schema': 'dfnd.shared_faces.nm.v1',
        'domain': 'closed_atomic_center_hull',
        'contact': 'strict_positive_clearance',
        'witness_encoding': 'rational_nm',
        'cells': cells,
        'nodes': nodes,
        'patches': patches,
        'seams': seams,
        'components': components,
        'openings': openings,
        'work': {
            'cells_by_rule': dict(sorted(rules.items())),
            'solid_mesh_faces': len(face_planes),
            'coplanar_overlaps': len(overlap_polygons),
            'faces_evaluated': sum(len(key) == 3 for key in atlas.supports),
            'edges_evaluated': sum(len(key) == 2 for key in atlas.supports),
        },
    }


def physical_states(network, states, graph):
    """Project strict availability onto carriers for legacy tetrahedron selectors."""
    from dataclasses import replace

    import numpy as np

    resident = np.array([bool(c['region_ids']) for c in graph['cells']])
    faces = {tuple(p['atom_indices']) for p in graph['patches']}
    permeable = np.array(
        [
            [
                tuple(sorted(int(network.atom_indices_map[i]) for i in f)) in faces
                for f in row
            ]
            for row in network.face_atom_keys_per_tet_face
        ]
    )
    for c in graph['cells']:
        if c['rule'] == 'flat':
            permeable[c['tetrahedron_id']] = False
    inactive = np.zeros_like(resident)
    return replace(
        states,
        resident=resident,
        finite_transit=resident,
        face_permeable=permeable,
        n_permeable_contacts=permeable.sum(axis=1),
        transit_connector=inactive,
        connector_candidate=inactive,
        terminal_contact=inactive,
        marginal_residence=inactive,
        face_marginal=np.zeros_like(permeable),
        intrusion_suspect=np.zeros_like(permeable),
    )


def opening_faces(graph, face_records):
    """Recover the native mesh carrier for every exact hull patch."""
    face_lookup = {
        (f['owner_tetrahedron_id'], tuple(sorted(f['atom_indices']))): f
        for f in face_records
    }
    clusters = defaultdict(list)
    for opening in graph['openings']:
        cluster = []
        for pid in opening['patch_ids']:
            patch = graph['patches'][pid]
            tid = graph['nodes'][patch['region_ids'][0]]['tetrahedron_id']
            face = face_lookup[tid, tuple(patch['atom_indices'])]
            cluster.append(
                dict(
                    face,
                    tetrahedron_id=tid,
                    opening_id=opening['id'],
                    patch_id=pid,
                    witness_nm=patch['witness_nm'],
                )
            )
        clusters[opening['component_id']].append(cluster)
    return clusters


def physical_boundary(graph, links, parameters, enabled):
    """Expose exact hull openings and their unique owning finite region."""
    boundary = {
        'schema': 'dfnd.shared_faces.boundary.nm.v1',
        'surface': {
            'kind': 'atomic_center_convex_hull',
            'substrate_key': parameters['substrate_key'],
        },
        'query': {
            'result_key': parameters['result_key'],
            'probe_radius': parameters['probe_radius'],
            'algorithm': 'shared_face_patches',
            'strict_inequality': 'clearance > probe_radius',
        },
        'status': 'resolved' if enabled else 'not_computed',
        'n_patches': len(graph['openings']) if enabled else None,
        'patches': [],
        'component_associations': {
            'status': 'resolved' if enabled else 'not_computed',
            'records': [],
        },
    }
    if enabled:
        for link in links:
            key = link['external_link_key']
            boundary['patches'].append(
                {'patch_id': key, 'face_patch_ids': link['patch_ids']}
            )
            boundary['component_associations']['records'].append(
                {
                    'patch_id': key,
                    'component_key': link['component_key'],
                    'status': 'resolved',
                    'face_patch_ids': link['patch_ids'],
                }
            )
    return boundary
