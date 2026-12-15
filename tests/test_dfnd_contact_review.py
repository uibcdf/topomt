"""Replay the geometric alternatives of #180 without changing native graph policies."""

from collections import Counter, defaultdict, deque
from hashlib import sha256
from pathlib import Path

import pytest

import topomt as tpm
from devtools.benchlab import passage_banks as passage
from devtools.benchlab.catalog_topology import _received_model
from devtools.benchlab.local_exit_reference import GROOVE, TUBE
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify import verify
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery
from topomt.dfnd.core.mesh_seams import boundary_faces
from topomt.dfnd.core.probe_regions import ProbeAtlas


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
    _, data, _, _ = passage._receive(case, radius, 'python')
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
