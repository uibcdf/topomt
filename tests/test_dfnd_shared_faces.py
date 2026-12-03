"""End-to-end strict probe-center connectivity on the frozen geometric controls."""

from collections import Counter

import pytest
import pyunitwizard as puw

import topomt as tpm
from topomt.dfnd import DFNDQuery


def strict_result(system, radius):
    query = DFNDQuery(
        probe_radius=puw.quantity(radius, 'angstroms'),
        connectivity_policy='shared_faces',
    )
    return tpm.get_topography(
        str(tpm.systems[system][f'{system}.pdb']), method='dfnd', query=query
    )


@pytest.mark.parametrize(('radius', 'count'), [(1.0, 1), (1.4, 2)])
def test_two_gates_reach_the_correct_regions_through_public_api(radius, count):
    topo = strict_result('separated_gates', radius)
    graph = topo.dfnd.dfn.region_graph
    assert len(graph['components']) == len(topo.dfnd.dfn.components.wet) == count
    assert len(graph['openings']) == count
    cell_b = next(c for c in graph['cells'] if c['atom_indices'] == [0, 1, 2, 4])
    nodes = [graph['nodes'][i] for i in cell_b['region_ids']]
    patches = graph['patches']
    exits = [{tuple(patches[i]['atom_indices']) for i in n['patch_ids']} for n in nodes]
    assert len(exits) == count
    assert any({(0, 1, 2), (0, 1, 4)} <= faces for faces in exits) == (count == 1)
    if count == 2:
        assert all({(0, 2, 4), (1, 2, 4)} <= faces for faces in exits)
        assert sorted(map(len, exits)) == [3, 3]
    parents = [f for f in topo.features.values() if hasattr(f, 'region_ids')]
    assert {tuple(sorted(f.region_ids)) for f in parents} == {
        tuple(c['region_ids']) for c in graph['components']
    }
    assert len({f.component_key for f in parents}) == count
    assert Counter(i for c in graph['components'] for i in c['opening_ids']) == {
        opening['id']: 1 for opening in graph['openings']
    }
    if radius == 1.0:
        later = topo.dfnd.at_probe(puw.quantity(1.4, 'angstroms'))
        assert len(later.dfn.region_graph['components']) == 2
        assert later.network is topo.dfnd.network


@pytest.mark.parametrize(
    ('radius', 'regions', 'ports'), [(1.2, 1, 4), (1.4, 1, 0), (1.7, 0, 0)]
)
def test_symmetric_cell_can_have_a_region_without_an_exit(radius, regions, ports):
    topo = strict_result('regular_tetrahedron', radius)
    graph = topo.dfnd.dfn.region_graph
    assert (len(graph['nodes']), len(graph['openings'])) == (regions, ports)
    if regions == 1 and ports == 0:
        assert [c.family for c in topo.dfnd.dfn.components.wet] == ['void']


def test_strict_dry_graph_keeps_solid_cells_and_their_shared_faces():
    data = strict_result('parallel_passages', 20.0).dfnd
    cells = data.dfn.region_graph['cells']
    solid = {c['tetrahedron_id'] for c in cells if c['rule'] != 'flat'}
    assert len(solid) == 28 and len(cells) == 31
    assert all(not c['region_ids'] for c in cells)
    banks = data.dfn.components.dry
    assert Counter(i for bank in banks for i in bank.node_indices) == Counter(solid)
    for bank in banks:
        assert set(bank.tetrahedron_support) == {
            tuple(cells[i]['atom_indices']) for i in bank.node_indices
        }
        assert bank.interface_ids
    dry_edges = {
        (edge['source_tetrahedron_id'], edge['target_tetrahedron_id'])
        for bank in banks
        for edge in bank.raw_record['dry_edges']
    }
    expected_edges = {
        (i, j) for i in solid for j in data.mesh.neighbors(i) if j in solid and i < j
    }
    assert dry_edges == expected_edges and dry_edges
    for cell in cells:
        i = cell['tetrahedron_id']
        neighbors = data.mesh.neighbors(i)
        assert data.dfn.graph.neighbors(i) == neighbors
        assert data.dfn.graph.neighbors(i, component_side='dry') == [
            j for j in neighbors if j in solid
        ]


def test_strict_graph_has_reciprocal_patches_and_separate_component_supports():
    topo = strict_result('parallel_passages', 1.4)
    data = topo.dfnd
    g = data.dfn.region_graph
    assert Counter(len(c['region_ids']) for c in g['cells'] if c['rule'] != 'flat') == {
        1: 14,
        2: 14,
    }
    assert sum(c['rule'] == 'flat' for c in g['cells']) == 3
    assert not data.dfn.components.dry
    for cell in g['cells']:
        tid = cell['tetrahedron_id']
        assert data.dfn.graph.neighbors(tid, component_side='dry') == []
        assert data.dfn.graph.neighbors(tid, component_side='wet') == [
            n for n in data.mesh.neighbors(tid) if g['cells'][n]['region_ids']
        ]
    for component in g['components']:
        start = component['region_ids'][0]
        reached, stack = {start}, [start]
        while stack:
            for neighbor in data.dfn.graph.region_neighbors(stack.pop()):
                if neighbor not in reached:
                    reached.add(neighbor)
                    stack.append(neighbor)
        assert reached == set(component['region_ids'])
    for opening in g['openings']:
        mouth = next(
            f
            for f in topo.features.values()
            if getattr(f, 'external_link_key', None) == opening['external_link_key']
        )
        assert mouth.patch_ids == opening['patch_ids']
        assert mouth.area is None
    with pytest.raises(ValueError, match='whole tetrahedra'):
        data.solvent_volume_measurement('WET-1', observable='probe_center')
    with pytest.raises(ValueError, match='Unknown local region'):
        data.dfn.graph.region_neighbors(-1)


def test_strict_cell_fallback_uses_the_nonvertex_atom_and_locates_each_exit():
    from fractions import Fraction

    from devtools.reference_validator.model import Atom, Model, Tetrahedron
    from devtools.reference_validator.power_cells import topology_certificate
    from devtools.reference_validator.verify.context import CheckedTopology
    from topomt.dfnd.core.probe_regions import ProbeAtlas

    coords = ((0, 0, 0), (4, 0, 0), (0, 4, 0), (0, 0, 4), (1, 1, 1))
    radii = (1, 1, 1, 1, Fraction(3, 2))
    ids = (0, 1, 2, 3)
    atlas = ProbeAtlas(coords, radii, 0)
    rule, pieces = atlas.regions(ids, atlas.planes(ids))
    assert rule == 'spatial'
    model = Model(
        tuple(Atom(i, p, r) for i, (p, r) in enumerate(zip(coords, radii))),
        0,
        Tetrahedron(coords[:4]),
        'a' * 64,
    )
    checked = CheckedTopology(model, topology_certificate(model))
    assert len(pieces) == checked.result['n_components'] > 0
    seen = set()
    for witness, ports in pieces:
        anchors = {
            str(i): tuple(Fraction(v, atlas.scale) for v in p)
            for i, p in enumerate([witness] + [p for _, p in ports])
        }
        locations = checked.query_anchors(anchors=anchors, pairs=[])['locations']
        assert {r['point_state'] for r in locations.values()} == {'free'}
        (region,) = {r['region_id'] for r in locations.values()}
        assert region not in seen
        seen.add(region)


@pytest.mark.parametrize('shift', [0, -(2**69)])
def test_lower_power_sites_preserve_exact_ties_and_near_ties(shift):
    from fractions import Fraction

    from topomt.dfnd.core.probe_regions import ProbeAtlas

    atlas = ProbeAtlas(
        [
            (shift + x, -shift + y, z)
            for x, y, z in [(0, 0, 0), (2, 0, 0), (1, 2, 0), (3, 1, 1)]
        ],
        [2, 2, 3, 1],
        0,
    )
    for dx in (0, Fraction(1, 2**90), -Fraction(1, 2**90)):
        q = (shift + 1 + dx, -shift + Fraction(3, 7), Fraction(-5, 11))
        exact = [i for i in atlas.sites if atlas.power(q, i) < atlas.power(q, 0)]
        assert list(atlas._lower_power_sites(q, 0)) == exact
        assert (1 in exact) == (dx > 0)


@pytest.mark.parametrize('size', [2, 3, 4])
def test_corner_filter_keeps_weighted_owners_and_matches_all_site_skeleton(
    size, monkeypatch
):
    from topomt.dfnd.core import probe_regions

    atlas = probe_regions.ProbeAtlas(
        [
            (0, 0, 0),
            (6, 0, 0),
            (0, 5, 0),
            (0, 0, 4),
            (0, 0, 0),
            (10, 0, 0),
            (50, 50, 50),
            (0, 0, -6),  # Its power at the origin equals the corner bound.
        ],
        [1, 1, 1, 1, 2, 8, 1, 1],
        0,
    )
    ids = tuple(range(size))
    corners = tuple(atlas.xyz[v] for v in ids)
    all_values = {i: tuple(atlas.power(p, i) for p in corners) for i in atlas.sites}
    original = probe_regions.PowerSupport
    reference = original(atlas, corners, all_values, size == 4)
    received = []

    def capture(atlas, points, values, spatial):
        received.extend(values)
        return original(atlas, points, values, spatial)

    monkeypatch.setattr(probe_regions, 'PowerSupport', capture)
    result = atlas.support(ids)
    assert {4, 5, 7} <= set(received)
    assert 6 not in received
    assert result.cells == reference.cells
    assert result.labels == reference.labels


def test_atom_contact_closes_a_free_interval_exactly():
    from fractions import Fraction

    from topomt.dfnd.core.probe_regions import ProbeAtlas

    # The two endpoint balls meet exactly halfway along their shared edge.
    r = 1
    for probe, intervals in [
        (Fraction(1, 2) - Fraction(1, 2**60), 1),
        (Fraction(1, 2), 0),
        (Fraction(1, 2) + Fraction(1, 2**60), 0),
    ]:
        atlas = ProbeAtlas([(0, 0, 0), (3, 0, 0)], [r, r], probe)
        assert len(atlas.support((0, 1)).pieces) == intervals
    with pytest.raises(ValueError, match='zero tolerances'):
        DFNDQuery(connectivity_policy='shared_faces', permeability_tolerance=1e-8)


def test_region_supports_survive_motion_and_report_a_split_at_fixed_probe():
    import numpy as np

    from topomt.dfnd import DelaunayFlowNetwork
    from topomt.dfnd.lineage import assign_tracks, match_results

    # Binary-exact coordinates in nm keep the same mesh under translation.
    base = (
        np.array(
            [(0, -1, 0), (0, 1, 0), (-4, 0, 1), (-4, 0, -1), (4, 0, 1), (4, 0, -1)]
        )
        / 4
    )
    frames = []
    for scale, offset in [(1.25, 0.0), (1.0, 0.0), (1.0, 0.5), (1.25, 0.5)]:
        net = DelaunayFlowNetwork.from_coordinates_and_radii(
            puw.quantity(base * scale + offset, 'nm'),
            puw.quantity(np.full(6, 0.2), 'nm'),
        )
        query = DFNDQuery(probe_radius=0.18, connectivity_policy='shared_faces')
        frames.append(net.get_topography(query=query)['raw']['wet_components'])
    assert list(map(len, frames)) == [1, 2, 2, 1]
    assert len({c['support_key'] for c in frames[1]}) == 2
    matches = match_results(frames[1], frames[2])
    assert len(matches) == 2 and all(m['exact'] for m in matches)
    assert {f['support_key'] for f in frames[0]} == {
        f['carrier_support_key'] for f in frames[0]
    }
    tracks = assign_tracks(frames)
    assert Counter(
        e['type'] for e in tracks['events'] if e['type'] in ('split', 'merge')
    ) == {'split': 1, 'merge': 1}


def test_symmetric_exit_signatures_keep_distinct_static_identities():
    from topomt.dfnd.region_graph import _region_supports

    cells = [{'atom_indices': [1, 2, 3, 4], 'region_ids': [0, 1]}]
    nodes = [
        {'patch_ids': [0], 'witness_nm': ['0', '1/2', '0']},
        {'patch_ids': [1], 'witness_nm': ['0', '-1/2', '0']},
    ]
    patches = [{'atom_indices': [1, 2, 3]}, {'atom_indices': [1, 2, 3]}]
    _region_supports(cells, nodes, patches)
    assert {n['support_basis'] for n in nodes} == {'frame_witness'}
    assert len({n['support_key'] for n in nodes}) == 2


def test_a_missing_interior_face_cannot_be_reported_as_a_hull_opening():
    from topomt.dfnd.core.mesh_seams import boundary_faces
    from topomt.dfnd.core.probe_regions import ProbeAtlas

    atlas = ProbeAtlas(
        [(0, 0, 0), (4, 0, 0), (0, 4, 0), (0, 0, 4), (0, 0, -4)], [1] * 5, 0
    )
    face = (0, 1, 2)
    plane = atlas.planes((0, 1, 2, 3))[face]
    with pytest.raises(ValueError, match='conforming solid mesh'):
        boundary_faces(atlas, {face: [plane]})


def test_opposite_diagonals_glue_only_through_free_patches_of_their_overlap():
    from types import SimpleNamespace

    import numpy as np

    from topomt.dfnd.region_graph import build_region_graph

    xyz = np.array(
        [(-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0), (0, 0, 1), (0, 0, -1)],
        dtype=float,
    )
    net = SimpleNamespace(
        atom_coords=xyz,
        atom_radii=np.full(6, 0.1),
        atom_indices_map=np.arange(6),
        tetra_atoms=np.array([(0, 1, 2, 4), (0, 2, 3, 4), (0, 1, 3, 5), (1, 2, 3, 5)]),
    )
    graph = build_region_graph(net, 0.0)
    assert (len(graph['components']), len(graph['openings'])) == (1, 1)
    assert len(graph['seams']) == 4
    for seam in graph['seams']:
        assert len(seam['region_ids']) == len(seam['patch_ids']) == 2
        for pid in seam['patch_ids']:
            assert not graph['patches'][pid]['on_hull']


def test_identical_delaunay_vertices_and_probe_do_not_determine_occupancy():
    from fractions import Fraction as Q

    from devtools.reference_validator.model import Atom, Model, Tetrahedron
    from devtools.reference_validator.power_cells import topology_certificate
    from devtools.reference_validator.verify import verify
    from topomt.dfnd.core.probe_regions import ProbeAtlas

    tet = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    probe = Q(1, 4)
    r = Q(23, 16)
    # The fifth center is outside the ordinary tetrahedron's circumsphere.
    xyz = tet + ((0, 0, 2),)
    for fifth_radius, expected in [(Q(1, 4), 1), (Q(9, 4), 0)]:
        radii = (r,) * 4 + (fifth_radius,)
        atlas = ProbeAtlas(xyz, radii, probe)
        ids = (0, 1, 2, 3)
        _, pieces = atlas.regions(ids, atlas.planes(ids))
        model = Model(
            tuple(Atom(i, x, radius) for i, (x, radius) in enumerate(zip(xyz, radii))),
            probe,
            Tetrahedron(tet),
            'b' * 64,
        )
        independently_checked = verify(model, topology_certificate(model))
        assert len(pieces) == independently_checked['n_components'] == expected
        assert all(not exits for _, exits in pieces)
        assert independently_checked['n_boundary_patches'] == 0


def test_shared_face_keyword_reaches_the_same_query_as_the_config_object():
    system = str(tpm.systems['separated_gates']['separated_gates.pdb'])
    probe = puw.quantity(1.4, 'angstroms')
    via_keyword = tpm.get_topography(
        system, method='dfnd', probe_radius=probe, connectivity_policy='shared_faces'
    )
    configured = tpm.get_topography(
        system,
        method='dfnd',
        query=DFNDQuery(probe_radius=probe, connectivity_policy='shared_faces'),
    )
    assert (
        via_keyword.dfnd.raw['parameters']['result_key']
        == configured.dfnd.raw['parameters']['result_key']
    )
    assert via_keyword.dfnd.dfn.region_graph == configured.dfnd.dfn.region_graph


def test_openmm_reports_a_synthetic_closure_during_integration():
    """Exercise the live positions-only reporter boundary on a ballistic control."""
    import numpy as np

    mm = pytest.importorskip('openmm')
    from openmm import app, unit

    from topomt.dfnd import DelaunayFlowNetwork

    base = (
        np.array(
            [(0, -1, 0), (0, 1, 0), (-4, 0, 1), (-4, 0, -1), (4, 0, 1), (4, 0, -1)]
        )
        / 4
    )
    topology = app.Topology()
    residue = topology.addResidue('SYN', topology.addChain())
    atoms = mm.System()
    for i in range(len(base)):
        topology.addAtom(f'C{i}', app.element.carbon, residue)
        atoms.addParticle(12 * unit.dalton)
    simulation = app.Simulation(
        topology,
        atoms,
        mm.VerletIntegrator(1 * unit.picosecond),
        mm.Platform.getPlatformByName('Reference'),
    )
    simulation.context.setPositions(1.25 * base * unit.nanometer)
    simulation.context.setVelocities(-0.05 * base * unit.nanometer / unit.picosecond)
    query = DFNDQuery(probe_radius=0.18, connectivity_policy='shared_faces')
    frames = []

    class Reporter:
        def describeNextReport(self, simulation):
            return {'steps': 1, 'periodic': False, 'include': ['positions']}

        def report(self, simulation, state):
            xyz = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            net = DelaunayFlowNetwork.from_coordinates_and_radii(
                puw.quantity(xyz.copy(), 'nm'),
                puw.quantity(np.full(len(xyz), 0.2), 'nm'),
            )
            graph = net.get_topography(query=query)['raw']['region_graph']
            frames.append((simulation.currentStep, len(graph['components'])))

    simulation.reporters.append(Reporter())
    simulation.step(5)
    assert frames == [(1, 1), (2, 1), (3, 1), (4, 2), (5, 2)]
