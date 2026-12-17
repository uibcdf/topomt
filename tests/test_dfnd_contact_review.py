"""Replay the independent geometric controls of #180 against the native policies."""

from collections import Counter, defaultdict, deque
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import pytest

import topomt as tpm
from devtools.benchlab import passage_banks as passage
from devtools.benchlab.catalog_topology import _received_model
from devtools.benchlab.local_exit_reference import GROOVE, TUBE
from devtools.benchlab.shore_bounds import _bounded_reach
from devtools.benchlab.shore_reach import _local_reach
from devtools.reference_validator.model import Tetrahedron
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify import verify
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
)
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery
from topomt.dfnd.core.mesh_seams import boundary_faces
from topomt.dfnd.core.probe_regions import ProbeAtlas
from topomt.dfnd.data import DFNDData


def _contacts(data):
    # Include blocked polygons. The free patch list alone misses those contacts.
    net = data.network
    atlas = ProbeAtlas(net.atom_coords, net.atom_radii, data.dfn.query.probe_radius)
    assert list(net.atom_indices_map) == list(range(len(net.atom_coords)))
    planes = defaultdict(list)
    owners = defaultdict(list)
    for cell in data.dfn.region_graph['cells']:
        if cell['rule'] == 'flat':
            continue
        for face, plane in atlas.planes(tuple(cell['atom_indices'])).items():
            planes[face].append(plane)
            owners[face].append(cell['tetrahedron_id'])
    hull, overlaps = boundary_faces(atlas, planes)
    sides: dict[tuple[int, tuple[int, int, int]], set[int]] = {
        (owners[f][0], f): set() for f in hull
    }
    for face, ids in owners.items():
        if len(ids) == 2:
            i, j = ids
            sides[i, face] = {j}
            sides[j, face] = {i}
    for a, b, _ in overlaps:
        (i,), (j,) = owners[a], owners[b]
        sides.setdefault((i, a), set()).add(j)
        sides.setdefault((j, b), set()).add(i)
    assert sides.keys() == {(i, f) for f, ids in owners.items() for i in ids}
    return sides


def _depth(links, roots):
    depth = dict.fromkeys(roots, 0)
    todo = deque(roots)
    while todo:
        i = todo.popleft()
        for j in links[i]:
            if j not in depth:
                depth[j] = depth[i] + 1
                todo.append(j)
    assert depth.keys() == links.keys()
    return depth


def _check_depth_sources(network, links, roots, depth, expected):
    # Compare the two independent choices while keeping all dry cells.
    # The triangle-only baseline counts a flat neighbor as a boundary.
    dry = set(links)
    simple = {i: dry.intersection(network.simplex_neighbors[i]) for i in dry}
    boundary = {i for i in dry if len(simple[i]) < 4}
    assert roots <= boundary
    assert all(simple[i] <= links[i] for i in dry)
    assert all({i, j} <= boundary for i in dry for j in links[i] - simple[i])
    baseline = _depth(simple, boundary)
    assert _depth(links, boundary) == baseline
    roots_only = _depth(simple, roots)
    assert all(baseline[i] <= depth[i] <= roots_only[i] for i in dry)
    assert (
        sum(depth[i] != baseline[i] for i in dry),
        sum(depth[i] != roots_only[i] for i in dry),
    ) == expected


def _check_positive_area(data, sides, links, near_wet, on_hull, depth):
    query = data.dfn.query.replace(dry_adjacency='positive_area')
    result = data.network.get_topography(query=query, backend='python')
    # Context keys include the full query, including the dry policy.
    graph = result['raw']['region_graph']
    reference = data.dfn.region_graph
    assert passage._geometry(graph) == passage._geometry(reference)
    assert (
        graph['components'][0]['component_key']
        != reference['components'][0]['component_key']
    )
    (bank,) = result['dry']['components']
    assert set(bank['tetrahedron_indices']) == set(links)
    edges = bank['dry_edges']
    assert len(edges) == sum(map(len, links.values())) // 2
    assert {
        (e['source_tetrahedron_id'], e['target_tetrahedron_id']) for e in edges
    } == {(i, j) for i, js in links.items() for j in js if i < j}
    assert bank['face_depth_by_tetrahedron'] == depth
    assert bank['wet_depth_by_tetrahedron'] == _depth(links, near_wet)
    assert bank['hull_depth_by_tetrahedron'] == _depth(links, on_hull)
    interfaces = result['dry']['interfaces']
    assert {
        (
            row['tetrahedron_id'],
            tuple(row['face_atoms_local']),
            row['neighbor_tetrahedron_id'],
        )
        for row in interfaces
    } == {
        (i, f, j)
        for (i, f), js in sides.items()
        if i in links
        for j in (js or {None})
        if j not in links
    }
    assert all(
        row['interface_kind'] == ('hull_blocked' if row['touches_hull'] else 'shore')
        and not row['touches_ocean']
        for row in interfaces
    )
    for record in [*edges, *interfaces]:
        assert Fraction(record['area_squared_nm4']) > 0
        if record['target_face_id'] not in (None, record['face_id']):
            assert len(record['polygon_nm']) >= 3
    for row in interfaces:
        target = row['neighbor_tetrahedron_id']
        assert row['target_region_ids'] == (
            [] if target is None else graph['cells'][target]['region_ids']
        )
    (lining,) = [
        m for m in result['dry']['motifs'] if m['motif_type'] == 'dry_resident_lining'
    ]
    assert set(lining['tetrahedron_ids']) == near_wet
    return DFNDData(data.network, result)


@pytest.mark.parametrize(
    'case, radius, lining, exposed, histogram, walls, mixed',
    [
        (GROOVE, 1.4, 59, 335, {0: 377, 1: 257, 2: 41}, 62, 3),
        (GROOVE, 2.2, 37, 338, {0: 374, 1: 282, 2: 48}, 40, 3),
        (TUBE, 1.4, 58, 37, {0: 92, 1: 130, 2: 132, 3: 46, 4: 2}, 80, 0),
        (TUBE, 1.2, 66, 36, {0: 98, 1: 140, 2: 117, 3: 33}, 88, 0),
    ],
)
def test_contact_support_on_single_wet_parent(
    case, radius, lining, exposed, histogram, walls, mixed
):
    model, data, _, _ = passage._receive(case, radius, 'python')
    graph = data.dfn.region_graph
    (parent,) = graph['components']
    wet = set(parent['tetrahedron_ids'])
    dry = {i for bank in data.dfn.components.dry for i in bank.node_indices}
    sides = _contacts(data)
    assert {i for i, _ in sides} == dry | wet
    assert dry.isdisjoint(wet)

    # A dry triangle can have both a wet neighbor and another dry neighbor.
    near_wet = {i for (i, _), js in sides.items() if i in dry and js & wet}
    on_hull = {i for (i, _), js in sides.items() if i in dry and not js}
    assert (len(near_wet), len(on_hull)) == (lining, exposed)
    links: dict[int, set[int]] = {i: set() for i in dry}
    for (i, _), js in sides.items():
        if i in dry:
            links[i].update(js & dry)
    assert all(i in links[j] for i in dry for j in links[i])
    depth = _depth(links, near_wet | on_hull)
    assert Counter(depth.values()) == histogram
    geometric = _check_positive_area(data, sides, links, near_wet, on_hull, depth)
    inventory = geometric.get_face_contacts()
    assert inventory['cells'].keys() == wet | dry
    recovered: dict[tuple[int, tuple[int, ...]], set[int]] = {}
    for piece in inventory['pieces'].values():
        pair = {s['tetrahedron_id'] for s in piece['sides']}
        for side in piece['sides']:
            i = side['tetrahedron_id']
            f = tuple(side['atom_indices'])
            recovered.setdefault((i, f), set()).update(pair - {i})
        if pair & dry:
            assert not piece['passages'] and piece['blocked_support'] == 'whole'
        if pair & dry and pair & wet:
            assert piece['kind'] == 'shore'
    assert recovered == sides
    if case == GROOVE and radius == 1.4:
        # Two polygons each carry parallel crossings. Four other wet pairs
        # touch without any passage across their common polygon.
        assert Counter(
            p['n_passages']
            for p in inventory['pieces'].values()
            if p['kind'] == 'wet_wet'
        ) == {0: 4, 1: 91, 2: 2}
        for policy in ('face', 'edge', 'vertex'):
            other = geometric.at_probe(
                puw.quantity(radius, 'angstroms'), dry_adjacency=policy
            )
            check = other.get_face_contacts()
            assert check['dry_adjacency'] == policy
            assert check['result_key'] != inventory['result_key']
            for field in ('mesh_key', 'cells', 'pieces'):
                assert check[field] == inventory[field]
    if radius == 1.4:
        with pytest.raises(ValueError, match='received model'):
            _local_reach(replace(model, probe=model.probe / 2), geometric)
        rows = _local_reach(model, geometric)
        with pytest.raises(ValueError, match='received model'):
            next(_bounded_reach(model, data))
        # The groove has a free vertex in the outer approximation just
        # outside the actual offset. A short inward step gives a strict pose.
        selected = 17 if case == GROOVE else rows[0]['dry_interface_id']
        (bounded,) = _bounded_reach(model, geometric, interface_id=selected)
        assert bounded['dry_interface_id'] == selected
        assert bounded['region_id'] == (33 if case == GROOVE else rows[0]['region_id'])
        assert bounded['status'] == 'reached'
        assert point_is_free(model, bounded['center_nm'])
        assert _squared(bounded['center_nm'], bounded['past_beach_nm']) < model.probe**2
        pairs = {
            (r['dry_interface_id'], n)
            for r in geometric.raw['dry_interfaces']
            if r['interface_kind'] == 'shore'
            for n in graph['cells'][r['neighbor_tetrahedron_id']]['region_ids']
        }
        assert len(rows) == len(pairs)
        assert {(r['dry_interface_id'], r['region_id']) for r in rows} == pairs
        assert {r['status'] for r in rows} == {'reached', 'unresolved'}
        confirmed = {r['dry_interface_id'] for r in rows if r['status'] == 'reached'}
        assert len({contact for contact, _ in pairs}) == (74 if case == GROOVE else 76)
        assert len(confirmed) == (8 if case == GROOVE else 38)
        xyz = {a.source_id: a.center for a in model.atoms}
        for row in rows:
            if row['status'] == 'unresolved':
                assert 'center_nm' not in row
                continue
            interface = geometric.raw['dry_interfaces'][row['dry_interface_id'] - 1]
            center, q, y = row['center_nm'], row['beach_nm'], row['past_beach_nm']
            assert point_is_free(model, center)
            assert max(_squared(center, v) for v in (q, y)) < model.probe**2
            for key, inside, outside in (
                ('tetrahedron_id', y, center),
                ('neighbor_tetrahedron_id', center, y),
            ):
                ids = graph['cells'][interface[key]]['atom_indices']
                cell = Tetrahedron(tuple(xyz[i] for i in ids))
                assert contains(cell, q) and contains(cell, inside)
                assert not contains(cell, outside)
        wet_depth = _depth(links, near_wet)
        hull_depth = _depth(links, on_hull)
        assert sum(wet_depth[i] != hull_depth[i] for i in dry) == (
            595 if case == GROOVE else 341
        )
    changes = {(GROOVE, 1.4): (227, 59), (GROOVE, 2.2): (248, 68)}
    _check_depth_sources(
        data.network,
        links,
        near_wet | on_hull,
        depth,
        changes.get((case, radius), (0, 0)),
    )

    # Preserve the unit of the native comparison, one original face per owner.
    admitted = {
        (graph['nodes'][node]['tetrahedron_id'], tuple(p['atom_indices']))
        for p in graph['patches']
        for node in p['region_ids']
    }
    boundary = {
        (i, f) for (i, f), js in sides.items() if i in wet and (not js or js & dry)
    }
    partly_open = {key for key in boundary & admitted if sides[key]}
    assert all(sides[key] & wet for key in partly_open)
    assert len(partly_open) == mixed
    blocked = boundary - admitted
    (native,) = data.raw['wet_components']
    assert len(blocked) == native['n_wall_faces'] == walls

    if case == GROOVE:
        # Identify the two tilings by atoms, independent of mesh row order.
        base = {195, 196, 219, 220}
        (flat,) = [c for c in graph['cells'] if set(c['atom_indices']) == base]
        assert flat['rule'] == 'flat' and not flat['region_ids']
        patches = {(i, f): js for (i, f), js in sides.items() if set(f) < base}
        assert len(patches) == 4
        assert all(
            i in dry and len(js) == 2 and js <= dry for (i, _), js in patches.items()
        )
    else:
        assert all(c['rule'] != 'flat' for c in graph['cells'])
        native_depth = {
            i: z
            for bank in data.dfn.components.dry
            for i, z in bank.raw_record['face_depth_by_tetrahedron'].items()
        }
        assert depth == native_depth


def test_open_faces_can_belong_to_a_different_wet_parent():
    path = Path(tpm.systems['separated_gates']['separated_gates.pdb'])
    query = DFNDQuery(
        probe_radius=puw.quantity(1.4, 'angstroms'), connectivity_policy='shared_faces'
    )
    topo = tpm.get_topography(str(path), method='dfnd', query=query)
    data = topo.dfnd
    model = _received_model(
        data, sha256(path.read_bytes()).hexdigest()
    ).with_center_hull()
    proof = verify(model, topology_certificate(model))
    assert (proof['n_components'], proof['n_boundary_patches']) == (2, 2)
    graph = data.dfn.region_graph
    assert not data.dfn.components.dry
    sides = _contacts(data)
    patches = graph['patches']
    assert {face for _, face in sides} == {tuple(p['atom_indices']) for p in patches}
    parents = {frozenset(c['region_ids']): c for c in data.raw['wet_components']}
    pockets = [f for f in topo.features.values() if isinstance(f, tpm.features.Pocket)]
    assert len(parents) == len(pockets) == 2
    missed = set()
    for pocket in pockets:
        regions = frozenset(pocket.region_ids)
        carriers = {graph['nodes'][n]['tetrahedron_id'] for n in regions}
        boundary = {
            f for (i, f), js in sides.items() if i in carriers and not js & carriers
        }
        admitted = {
            tuple(p['atom_indices'])
            for p in patches
            if regions.intersection(p['region_ids'])
        }
        missing = boundary - admitted
        assert len(missing) == parents[regions]['n_wall_faces'] == 2
        missed.add(frozenset(missing))
    assert missed == {
        frozenset({(0, 1, 2), (0, 1, 3)}),
        frozenset({(0, 1, 4), (0, 1, 5)}),
    }


def test_positive_area_requires_strict_geometry_and_preserves_missing_depth():
    with pytest.raises(ValueError, match='shared_faces'):
        DFNDQuery(dry_adjacency='positive_area')
    path = str(tpm.systems['parallel_passages']['parallel_passages.pdb'])
    topo = tpm.get_topography(
        path,
        method='dfnd',
        probe_radius=puw.quantity(3.0, 'angstroms'),
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
    )
    data = topo.dfnd
    assert data.dfn.query.dry_adjacency == 'positive_area'
    (bank,) = data.dfn.components.dry
    assert len(bank.node_indices) == 28
    assert len(data.dfn.components.interfaces) == 24
    assert min(bank.hull_depth_by_tetrahedron.values()) == 0
    assert bank.wet_depth_by_tetrahedron == dict.fromkeys(bank.node_indices)
    inventory = data.get_face_contacts()
    assert set(inventory['cells']) == set(bank.node_indices)
    assert (
        sum(piece['kind'] == 'dry_hull' for piece in inventory['pieces'].values()) == 24
    )
    assert (
        bank.hull_depth_by_tetrahedron == bank.raw_record['face_depth_by_tetrahedron']
    )
    assert all(row['touches_hull'] for row in data.raw['dry_interfaces'])
    # Here all three flat rows lie on the exterior. Six solid faces look
    # internal in the raw neighbor table but belong to the geometric hull.
    assert (
        sum(
            data.network.simplex_neighbors[row['tetrahedron_id'], row['face_index']]
            >= 0
            for row in data.raw['dry_interfaces']
        )
        == 6
    )
    changed = data.at_probe(puw.quantity(1.4, 'angstroms'))
    assert changed.dfn.query.dry_adjacency == 'positive_area'
    assert not changed.dfn.components.dry
