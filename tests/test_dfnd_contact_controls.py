"""Known center topology, subdivision and probe-body controls for the #180 review."""

from fractions import Fraction as F
from itertools import combinations, product
from types import SimpleNamespace

import numpy as np
import pytest

from devtools.benchlab import passage_banks as passage
from devtools.reference_validator.model import Box, Model, Tetrahedron, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify import verify
from devtools.reference_validator.verify.geometry import (
    contains,
    point_is_free,
    segment_is_free,
    volume,
)
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd.config import DFNDQuery
from topomt.dfnd.core.dry_contacts import _DryContacts
from topomt.dfnd.data import DFNDData
from topomt.dfnd.graph import DelaunayFlowNetwork
from topomt.dfnd.region_graph import build_region_graph

_PYRAMIDS = [(-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0), (0, 0, 2), (0, 0, -2)]
_SIDES = {(0, 1), (1, 2), (2, 3), (0, 3)}


def _check_hull(xyz, radii, probe, counts):
    # The validator constructs the whole hull from the sites, without a DFND mesh.
    box = Box(point((-2, -2, -2)), point((2, 2, 2)))
    model = Model.from_spheres(xyz, radii, probe, domain=box)
    hull = model.with_center_hull()
    proof = verify(hull, topology_certificate(hull))
    assert (proof['n_components'], proof['n_boundary_patches']) == counts
    return hull


def _triangulations(
    backend, radii, probe, *, both_diagonals=False, contacts=None, networks=None
):
    upper = [(0, 1, 2, 4), (0, 2, 3, 4)]
    matched = [(0, 1, 2, 5), (0, 2, 3, 5)]
    crossed = [(0, 1, 3, 5), (1, 2, 3, 5)]
    pairs = [(upper, matched), (upper, crossed)]
    if both_diagonals:
        pairs.append(([(0, 1, 3, 4), (1, 2, 3, 4)], crossed))
    for top, lower in pairs:
        different = top == upper and lower == crossed
        solid = top + lower
        mesh = solid + ([(0, 1, 2, 3)] if different else [])
        network = SimpleNamespace(
            atom_coords=np.array(_PYRAMIDS, dtype=float),
            atom_radii=np.array(radii, dtype=float),
            atom_indices_map=np.arange(6),
            tetra_atoms=np.array(mesh),
        )
        dry = None
        if contacts is not None or networks is not None:
            faces = np.array([list(combinations(t, 3)) for t in mesh])
            network.face_atom_keys_per_tet_face = faces
            _, inverse = np.unique(faces.reshape(-1, 3), axis=0, return_inverse=True)
            network.face_ids_per_tet_face = inverse.reshape(-1, 4) + 1
            network.face_r_gates_per_tet_face = np.zeros((len(mesh), 4))
        if networks is not None:
            networks.append(network)
        if contacts is not None:
            dry = _DryContacts()
            contacts.append(dry)
        graph = build_region_graph(
            network, float(probe), backend=backend, dry_contacts=dry
        )
        if different:
            flat = graph['cells'][4]
            assert flat['rule'] == 'flat' and not flat['region_ids']
        yield graph, solid, different


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('probe', [F(1, 4), F(7, 16), F(1, 2)])
def test_inventory_recovers_both_tilings_including_blocked_overlaps(backend, probe):
    from topomt.dfnd.face_contacts import _contact_pieces

    networks: list[SimpleNamespace] = []
    for graph, solid, crossed in _triangulations(
        backend, [1] * 6, probe, networks=networks
    ):
        cells, pieces = _contact_pieces(networks[-1], float(probe), graph)
        assert set(cells) == set(range(4))
        assert len(pieces) == (14 if crossed else 12)
        base = [
            p for p in pieces.values() if all(F(v[2]) == 0 for v in p['polygon_nm'])
        ]
        assert len(base) == (4 if crossed else 2)
        coverage: dict[int, F] = {}
        for p in base:
            a, b, c = [tuple(map(F, v)) for v in p['polygon_nm']]
            area = (
                abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) / 2
            )
            assert area == (1 if crossed else 2)
            assert p['kind'] == ('dry_dry' if probe == F(1, 2) else 'wet_wet')
            assert len(p['passages']) == (1 if probe == F(1, 4) else 0)
            for s in p['sides']:
                i = s['tetrahedron_id']
                assert s['atom_indices'] == list(solid[i][:3])
                coverage[i] = coverage.get(i, F(0)) + area
            for hit in p['passages']:
                assert len(hit['patch_ids']) == (2 if crossed else 1)
                if crossed:
                    seam = graph['seams'][hit['seam_id']]
                    assert hit['witness_nm'] == seam['witness_nm']
                    for side, pid, rid in zip(
                        p['sides'], hit['patch_ids'], hit['region_ids'], strict=True
                    ):
                        assert (
                            graph['patches'][pid]['atom_indices']
                            == side['atom_indices']
                        )
                        assert graph['patches'][pid]['region_ids'] == [rid]
        assert coverage == dict.fromkeys(range(4), 2)


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_same_probe_sweep_can_cross_a_shore_or_remain_in_one_wet_cell(backend):
    radii = [F(1, 4)] * 3 + [F(3, 4), F(3, 2), F(3, 2)]
    p = F(5, 8)
    hull = _check_hull(_PYRAMIDS, radii, p, (2, 2))

    def squared(a, b):
        return sum((i - j) ** 2 for i, j in zip(a, b, strict=True))

    assert all(
        squared(a.center, b.center) > (a.radius + b.radius) ** 2
        for a, b in combinations(hull.atoms, 2)
    )
    z = F(1, 2048)
    center = point((F(67, 96), F(17, 96), z))
    on_plane = point((F(7, 16), F(7, 16), z))
    beyond = point((F(7, 16) - F(1, 512), F(7, 16) + F(1, 512), z))
    assert segment_is_free(hull, center, point((1, 0, 0)))
    for y in (on_plane, beyond):
        assert not point_is_free(hull, y) and squared(center, y) < p**2
        assert all(squared(a.center, y) > a.radius**2 for a in hull.atoms)

    contacts: list[_DryContacts] = []
    variants = _triangulations(
        backend, radii, p, both_diagonals=True, contacts=contacts
    )
    expected = ([2, 0, 2, 0], [2, 0, 1, 1], [1, 1, 1, 1])
    for (graph, solid, _), counts in zip(variants, expected, strict=True):
        cells = [Tetrahedron(tuple(point(_PYRAMIDS[i]) for i in t)) for t in solid]
        for cell, count, row in zip(cells, counts, graph['cells'][:4], strict=True):
            local = Model.from_spheres(_PYRAMIDS, radii, p, domain=cell)
            proof = verify(local, topology_certificate(local))
            assert proof['n_components'] == len(row['region_ids']) == count
        dry = [i for i, n in enumerate(counts) if not n]
        assert sum(volume(cells[i]) for i in dry) == len(dry) * F(4, 3)
        assert len(graph['components']) == len(graph['openings']) == 2
        assert {len(c['opening_ids']) for c in graph['components']} == {1}
        assert {
            frozenset(
                tuple(graph['patches'][i]['atom_indices']) for i in o['patch_ids']
            )
            for o in graph['openings']
        } == {frozenset({(a, b, 4), (a, b, 5)}) for a, b in [(0, 1), (1, 2)]}
        owners = [
            [i for i, cell in enumerate(cells) if contains(cell, y)]
            for y in (center, on_plane, beyond)
        ]
        assert owners == ([[0], [0, 1], [1]] if dry else [[1], [1], [1]])
        records = contacts[-1]
        assert len(records.edges) == int(len(dry) == 2)
        shores = [r for r in records.interfaces if r['interface_kind'] == 'shore']
        assert len(shores) == {2: 2, 1: 3, 0: 0}[len(dry)]
        for row in shores:
            assert row['tetrahedron_id'] in dry
            assert counts[row['neighbor_tetrahedron_id']]
            assert (
                len(row['target_region_ids']) == counts[row['neighbor_tetrahedron_id']]
            )
            if row['face_id'] == row['target_face_id']:
                assert F(row['area_squared_nm4']) == 8
            else:
                assert F(row['area_squared_nm4']) == 1
                assert ['0', '0', '0'] in row['polygon_nm']


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize(
    'probe, groups, openings, passages',
    [(F(1, 4), 1, 8, 4), (F(3, 8), 1, 0, 4), (F(7, 16), 2, 0, 0), (F(1, 2), 0, 0, 0)],
)
def test_diagonal_change_on_the_same_hull(backend, probe, groups, openings, passages):
    radii = [1] * 6
    _check_hull(_PYRAMIDS, radii, probe, (groups, openings))
    contacts: list[_DryContacts] = []
    for graph, solid, different in _triangulations(
        backend, radii, probe, contacts=contacts
    ):
        assert len(graph['components']) == groups
        assert len(graph['openings']) == openings
        owners = [c['tetrahedron_ids'] for c in graph['components']]
        expected = {0: [], 1: [[0, 1, 2, 3]], 2: [[0, 1], [2, 3]]}
        assert sorted(owners) == expected[groups]
        patches = graph['patches']
        # A hull triangle uses a square side. Tip plus diagonal is internal.
        hull = {(i, j, tip) for i, j in _SIDES for tip in (4, 5)}
        assert {tuple(p['atom_indices']) for p in patches if p['on_hull']} == (
            hull if openings else set()
        )
        assert {p['id'] for p in patches if p['on_hull']} == {
            pid for opening in graph['openings'] for pid in opening['patch_ids']
        }
        assert len(graph['seams']) == (passages if different else 0)
        pairs = {
            tuple(
                sorted(graph['nodes'][i]['tetrahedron_id'] for i in seam['region_ids'])
            )
            for seam in graph['seams']
        }
        assert pairs == (
            set(product((0, 1), (2, 3))) if different and passages else set()
        )
        for seam in graph['seams']:
            for pid, node in zip(seam['patch_ids'], seam['region_ids'], strict=True):
                assert patches[pid]['region_ids'] == [node]
                assert seam['id'] in patches[pid]['seam_ids']
                assert seam['id'] in graph['nodes'][node]['seam_ids']
        if not groups:
            # At full exclusion the same four solid cells are available to both policies.
            assert all(not c['region_ids'] for c in graph['cells'])
            face, links = passage._partition(solid, 3)
            edge, _ = passage._partition(solid, 2)
            overlaps = passage._seams(dict(enumerate(_PYRAMIDS)), solid, solid)
            assert len(face) == (2 if different else 1)
            assert len(overlaps) == (4 if different else 0)
            records = contacts[-1]
            assert len(records.interfaces) == 8
            assert all(r['touches_hull'] for r in records.interfaces)
            assert len(records.edges) == (6 if different else 4)
            # Crossed diagonals cut the same square into four unit triangles.
            squares = sorted(F(e['area_squared_nm4']) for e in records.edges)
            assert squares == ([1] * 4 if different else [4, 4]) + [8, 8]
            assert (
                passage._connected(4, links + [s['nodes'] for s in overlaps])
                == edge
                == [[0, 1, 2, 3]]
            )


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_split_cells_keep_the_same_four_exits_across_a_diagonal_change(backend):
    radii = [F(1, 2)] * 4 + [F(7, 4)] * 2
    probe = F(3, 8)
    _check_hull(_PYRAMIDS, radii, probe, (4, 4))
    for graph, solid, different in _triangulations(backend, radii, probe):
        for cell, ids in zip(graph['cells'][:4], solid, strict=True):
            domain = Tetrahedron(tuple(point(_PYRAMIDS[i]) for i in ids))
            model = Model.from_spheres(_PYRAMIDS, radii, probe, domain=domain)
            proof = verify(model, topology_certificate(model))
            assert proof['n_components'] == len(cell['region_ids']) == 2

        # A wrong pairing can preserve the totals. Each opening must join
        # the two hull triangles above and below the same side of the square.
        assert len(graph['openings']) == len(graph['components']) == 4
        assert len(graph['seams']) == (4 if different else 0)
        openings = {o['id']: o for o in graph['openings']}
        seen = set()
        for component in graph['components']:
            assert len(component['region_ids']) == 2
            (oid,) = component['opening_ids']
            opening = openings[oid]
            assert opening['component_id'] == component['id']
            faces = {
                tuple(graph['patches'][pid]['atom_indices'])
                for pid in opening['patch_ids']
            }
            (side,) = {face[:2] for face in faces}
            assert faces == {(*side, 4), (*side, 5)}
            assert set(component['tetrahedron_ids']) == {
                i for i, tet in enumerate(solid) if set(side) <= set(tet)
            }
            seen.add(side)
        assert seen == _SIDES


def test_opposite_octants_share_only_the_center():
    # Subdivide the octahedron into eight cells and mark two as dry.
    # This tests mesh incidence alone, independently of any probe model.
    xyz = [
        (0, 0, 0),
        (1, 0, 0),
        (-1, 0, 0),
        (0, 1, 0),
        (0, -1, 0),
        (0, 0, 1),
        (0, 0, -1),
    ]
    mesh = [(0, i, j, k) for i, j, k in product((1, 2), (3, 4), (5, 6))]
    dry = [mesh[0], mesh[-1]]
    assert set(dry[0]).intersection(dry[1]) == {0}
    assert passage._partition(dry, 2) == passage._partition(dry, 3) == ([[0], [1]], [])
    assert not passage._seams(dict(enumerate(xyz)), mesh, dry)

    # At the centroid of each hull triangle the distances to the center
    # and tips exceed 1/2 and 3/4 respectively. On any radial triangle,
    # beyond radius 1/2 at least one tip is too close for passage.
    radii = [F(3, 8)] + [F(5, 8)] * 6
    probe = F(1, 8)
    _check_hull(xyz, radii, probe, (8, 8))
    labels = [51, 13, 21, 9, 7, 80, 16]
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(xyz, 'nm'),
        puw.quantity(list(map(float, radii)), 'nm'),
        atom_indices=labels,
    )
    query = DFNDQuery(probe_radius=float(probe), connectivity_policy='shared_faces')
    data = DFNDData(network, network.get_topography(query=query))
    contacts = data.get_face_contacts()
    assert contacts['structure_index'] is None
    assert len(data.dfn.region_graph['components']) == 8
    assert len(contacts['cells']) == 8
    assert len(contacts['pieces']) == 20
    assert {c['face_class'] for c in contacts['cells'].values()} == {'coast'}
    pairs = set()
    for piece in contacts['pieces'].values():
        if piece['kind'] == 'wet_hull':
            assert piece['n_passages'] == 1
            continue
        assert piece['kind'] == 'wet_wet' and piece['blocked_support'] == 'whole'
        a, b = piece['sides']
        assert labels[0] in a['atom_indices'] == b['atom_indices']
        pairs.add(frozenset((a['tetrahedron_id'], b['tetrahedron_id'])))
    assert len(pairs) == 12
    for (i, left), (j, right) in combinations(contacts['cells'].items(), 2):
        common = set(left['atom_indices']) & set(right['atom_indices'])
        assert (frozenset((i, j)) in pairs) == (len(common) == 3)


_UNIT = F(1, 16)
_FIVE = [
    point([v * _UNIT for v in row])
    for row in ((3, 4, 0), (3, -4, 0), (-5, 0, 0), (0, 0, 12), (0, 0, -3))
]


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize(
    'radius, probe, openings, gap_sign',
    [
        (F(5, 2), F(7, 2), 1, -1),
        (F(5, 2), F(15, 4), 1, 0),
        (F(5, 2), F(31, 8), 1, 1),
        (F(5, 2), F(4), 3, 1),
        (F(5, 2), F(9, 2), 0, 1),
        (F(2), F(5), 0, -1),
    ],
)
def test_blocked_base_and_body_threshold(backend, radius, probe, openings, gap_sign):
    atom_radius, p = radius * _UNIT, probe * _UNIT
    _check_hull(_FIVE, [atom_radius] * 5, p, (1, openings))
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(np.asarray(_FIVE, dtype=float), 'nm'),
        puw.quantity(np.full(5, float(atom_radius)), 'nm'),
    )
    query = DFNDQuery(probe_radius=float(p), connectivity_policy='shared_faces')
    result = network.get_topography(query=query, backend=backend, workers=1)
    graph = result['raw']['region_graph']
    assert len(graph['components']) == len(result['dry']['components']) == 1
    assert len(graph['openings']) == openings
    assert all(patch['atom_indices'] != [0, 1, 2] for patch in graph['patches'])
    states = {
        tuple(c['atom_indices']): result['raw']['tetrahedra'][c['tetrahedron_id']][
            'combined_class'
        ]
        for c in graph['cells']
    }
    assert states == {
        (0, 1, 2, 3): 'wet_coast' if openings else 'wet_sealed',
        (0, 1, 2, 4): 'dry_sealed',
    }

    # The base vertices have common circumradius 5. The barycentric upper
    # bound on nearest-atom distance is attained on the axis (see the review).
    distance2 = (atom_radius + p) ** 2 - (5 * _UNIT) ** 2
    assert (3 * _UNIT) ** 2 < distance2 < (5 * _UNIT) ** 2
    assert (distance2 > p**2) - (distance2 < p**2) == gap_sign
    for tip in (3, 4):
        cell = Tetrahedron((*_FIVE[:3], _FIVE[tip]))
        model = Model.from_spheres(_FIVE, [atom_radius] * 5, p, domain=cell)
        proof = verify(model, topology_certificate(model))
        expected = (1, openings) if tip == 3 else (0, 0)
        assert (proof['n_components'], proof['n_boundary_patches']) == expected

    if gap_sign < 0:
        height, penetration = (
            (F(27, 8), F(1, 16)) if openings else (F(119, 24), F(1, 48))
        )
        x = point((0, 0, height * _UNIT))
        y = point((0, 0, -penetration * _UNIT))
        top = Tetrahedron((*_FIVE[:3], _FIVE[3]))
        bottom = Tetrahedron((*_FIVE[:3], _FIVE[4]))
        assert point_is_free(
            Model.from_spheres(_FIVE, [atom_radius] * 5, p, domain=top), x
        )
        assert contains(bottom, y) and 0 < x[2] - y[2] < p


def test_opposite_dry_vertex_can_bound_a_wet_region_by_contact_in_the_limit():
    # Move just the lower tip. Its expanded sphere now limits the center
    # above the common base. All lengths below use the same 1/16 nm unit.
    sites = _FIVE[:4] + [point((0, 0, -F(21, 8) * _UNIT))]
    radii = [F(5, 2) * _UNIT] * 5
    p = F(7, 2) * _UNIT
    _check_hull(sites, radii, p, (1, 1))
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(np.array(sites, float), 'nm'),
        puw.quantity(np.array(radii, float), 'nm'),
    )
    query = DFNDQuery(
        probe_radius=float(p),
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
    )
    result = network.get_topography(query=query)
    (shore,) = [
        i for i in result['dry']['interfaces'] if i['interface_kind'] == 'shore'
    ]
    cells = result['raw']['region_graph']['cells']
    assert cells[shore['neighbor_tetrahedron_id']]['atom_indices'] == [0, 1, 2, 3]
    assert cells[shore['tetrahedron_id']]['atom_indices'] == [0, 1, 2, 4]
    wet = Tetrahedron(tuple(sites[:4]))
    dry = Tetrahedron((*sites[:3], sites[4]))
    for domain, n in ((wet, 1), (dry, 0)):
        model = Model.from_spheres(sites, radii, p, domain=domain)
        assert verify(model, topology_certificate(model))['n_components'] == n
    model = Model.from_spheres(sites, radii, p, domain=wet)
    limit = point((0, 0, F(27, 8) * _UNIT))
    touch = point((0, 0, -_UNIT / 8))
    assert contains(wet, limit) and contains(dry, touch)
    assert limit[2] - touch[2] == p and touch[2] - sites[4][2] == radii[4]
    assert not point_is_free(model, limit)
    assert all(
        sum((u - v) ** 2 for u, v in zip(limit, a)) > (radii[0] + p) ** 2
        for a in sites[:4]
    )
    for k in (4, 16, 64):
        center = point((0, 0, limit[2] + _UNIT / 2**k))
        assert point_is_free(model, center)
        assert center[2] < p and center[2] - touch[2] > p
