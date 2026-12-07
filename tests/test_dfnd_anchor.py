"""Fixed-point fit and finite-hull access on independently identified supports."""

import json
from fractions import Fraction
from hashlib import sha256

import numpy as np
import pytest

import topomt as tpm
from devtools.benchlab import catalog_topology
from devtools.benchlab.ball_study import quantity
from devtools.reference_validator.model import decode_point, decode_scalar
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from tests.test_benchlab_public_topography import ROOT, molecular_input
from tests.test_benchlab_strict_concavities import read_reference
from topomt import pyunitwizard as puw
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery, available_dfnd_backends
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.data import DFNDData


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_shell_origin_reaches_the_certified_opening_then_becomes_enclosed_and_excluded(
    backend,
):
    case = 'shell_with_opening'
    system, selected, fixture, _, _ = molecular_input(case, coordinate_unit='nm')
    folder = ROOT / case / 'artifacts/shell_with_opening_v1'
    assert sha256((folder / 'input.json').read_bytes()).hexdigest() == (
        '3a62da60d3812707f254d7a393f61e9f2f241fa103a9a546afa2d12d1d2b4b77'
    )
    origin = puw.quantity(fixture['derivation']['origin']['values'], 'angstroms')
    profiles = [('free', 'open'), ('free', 'enclosed'), ('overlap', 'excluded')]
    for i, expected in enumerate(profiles):
        model, reference = read_reference(case, f'profile_{i}')
        probe = puw.quantity(float(decode_scalar(model['probe'])), 'nm')
        if i == 0:
            topo = tpm.get_topography(
                system,
                method='dfnd',
                selection=selected,
                min_size=0,
                connectivity_policy='shared_faces',
                probe_radius=probe,
                backend=backend,
            )
            data = topo.dfnd
            np.testing.assert_array_equal(data.mesh.atoms.index_map, selected)
            np.testing.assert_array_equal(
                data.mesh.atoms.coords,
                np.array(
                    [decode_point(a['center']) for a in model['atoms']], dtype=float
                ),
            )
            # The earlier independent uniform-expansion check uses this
            # same molecular radius. Preserve the direction and measured size.
            (reference_radius,) = {
                float(decode_scalar(a['radius'])) for a in model['atoms']
            }
            assert np.all(
                data.mesh.atoms.radii == np.nextafter(reference_radius, np.inf)
            )
        else:
            data = topo.dfnd.at_probe(probe, min_size=0, backend=backend)
        result = locate_anchor(data, origin, backend=backend)
        assert (result['fit'], result['access']) == expected
        assert result['hull'] == 'interior'
        assert result['anchor_nm'] == ['0', '0', '0']
        assert result['structure_index'] == 0
        assert result['result_key'] == data.raw['parameters']['result_key']
        assert Fraction(result['probe_radius_nm']) == decode_scalar(model['probe'])
        graph = data.dfn.region_graph
        if expected[0] == 'free':
            assert len(result['openings']) == reference['n_boundary_patches']
            assert result['region_ids']
            assert {
                graph['nodes'][j]['component_id'] for j in result['region_ids']
            } == {result['component_id']}
        if expected[1] == 'open':
            (opening,) = result['openings']
            assert {
                tuple(graph['patches'][j]['atom_indices']) for j in opening['patch_ids']
            } == {(6, 7, 8)}
        elif expected[1] == 'enclosed':
            assert result['openings'] == []
        else:
            assert result['component_id'] is None and result['openings'] is None

    # The lower endpoint has a complete origin path. At the upper endpoint
    # the frozen independent certificate covers the whole hull.
    bracket = json.loads(
        (folder.parent / 'access_bracket_v2/verification.json').read_text()
    )
    for key, access in [
        ('origin_access_lower_probe', 'open'),
        ('origin_enclosed_upper_probe', 'enclosed'),
    ]:
        probe = puw.quantity(bracket[key], bracket['length_unit'])
        observed = locate_anchor(
            topo.dfnd.at_probe(probe, backend=backend), origin, backend=backend
        )
        assert (observed['fit'], observed['access']) == ('free', access)


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_dumbbell_chambers_lose_their_connection_while_both_stay_enclosed(backend):
    from devtools.benchlab.probe_radius_tree import probe_radius_tree

    folder = ROOT / 'dumbbell/artifacts/dumbbell_v1'
    protocol = json.loads((folder / 'protocol.json').read_text())
    anchors = quantity(protocol['anchors'], 'anchors', 'nm')
    reference = json.loads((folder / 'reference_verification.json').read_text())
    assert (
        reference['input_sha256']
        == protocol['input_sha256']
        == sha256((folder / 'input.json').read_bytes()).hexdigest()
    )
    assert (
        reference['protocol_sha256']
        == sha256((folder / 'protocol.json').read_bytes()).hexdigest()
    )
    assert (
        reference['anchor_connection_1.4A']
        == reference['anchor_separation_2.2A']
        == 'certified'
    )
    assert reference['anchor_enclosure_1.4A'] == 'certified'
    model, inventory = read_reference('dumbbell', 'profile_0')
    model_large, inventory_large = read_reference('dumbbell', 'profile_1')
    assert model['atoms'] == model_large['atoms']
    assert (
        model['source_sha256']
        == model_large['source_sha256']
        == protocol['input_sha256']
    )
    coords = [[float(v) for v in decode_point(a['center'])] for a in model['atoms']]
    radii = [float(decode_scalar(a['radius'])) for a in model['atoms']]
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(coords, 'nm'),
        puw.quantity(radii, 'nm'),
        atom_indices=[a['source_id'] for a in model['atoms']],
    )
    query = DFNDQuery(
        probe_radius=float(decode_scalar(model['probe'])),
        connectivity_policy='shared_faces',
    )
    first = DFNDData(
        network, network.get_topography(query=query, backend=backend, min_size=0)
    )
    second = first.at_probe(
        puw.quantity(float(decode_scalar(model_large['probe'])), 'nm'), backend=backend
    )
    assert second.network is first.network
    for data, receipt, distinct_owners in (
        (first, inventory, 1),
        (second, inventory_large, 2),
    ):
        graph = data.dfn.region_graph
        assert len(graph['openings']) == receipt['n_boundary_patches']
        assert len(graph['components']) == receipt['n_components']
        owners = set()
        for anchor in anchors:
            result = locate_anchor(data, anchor, backend=backend)
            assert (result['hull'], result['fit'], result['access']) == (
                'interior',
                'free',
                'enclosed',
            )
            assert result['region_ids'] and result['component_id'] is not None
            assert result['openings'] == []
            owners.add(result['component_id'])
        assert len(owners) == distinct_owners

    tree = probe_radius_tree(
        first,
        puw.quantity(
            [first.dfn.query.probe_radius, second.dfn.query.probe_radius], 'nm'
        ),
        anchors={'left': anchors[0], 'right': anchors[1]},
        backend=backend,
    )
    higher, lower = tree['levels']
    for cut, expected in ((higher, inventory_large), (lower, inventory)):
        assert len(cut['regions']) == expected['n_components']
        assert len(cut['openings']) == expected['n_boundary_patches']
        assert all(p['access'] == 'enclosed' for p in cut['anchors'].values())
    (interval,) = tree['intervals']
    assert interval['regions']['complete'] and interval['openings']['complete']
    high_ids = {p['component_id'] for p in higher['anchors'].values()}
    (low_id,) = {p['component_id'] for p in lower['anchors'].values()}
    assert len(high_ids) == 2
    assert any(
        high_ids.issubset(join['larger_ids']) and join['smaller_id'] == low_id
        for join in interval['regions']['joins']
    )


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_pinhole_origin_gains_the_off_axis_opening_at_the_smaller_probe(backend):
    case = 'two_openings_pinhole'
    receipt = catalog_topology.read_reference(case)
    profiles = {p['probe_angstroms']: p for p in receipt['profiles']}
    # Reuse each exact hull position at both radii, independent of DFN patch IDs.
    points = [decode_point(p) for p in profiles[1.0]['opening_points_nm']]
    wide, pinhole = sorted(points, key=lambda p: p[1], reverse=True)
    assert wide[1] > 0 > pinhole[1]
    data = catalog_topology.run(case, 1.4, backend=backend).dfnd
    for radius in (1.4, 1.0):
        profile = profiles[radius]
        if radius == 1.0:
            data = data.at_probe(
                puw.quantity(float(decode_scalar(profile['probe_nm'])), 'nm'),
                backend=backend,
            )
        model = catalog_topology._received_model(data, receipt['pdb_sha256'])
        assert model.digest == profile['input_box_model_sha256']
        named = profile['named_points']
        origin = locate_anchor(
            data,
            puw.quantity(decode_point(named['interior']['point']), 'nm'),
            backend=backend,
        )
        assert (origin['fit'], origin['access']) == ('free', 'open')
        assert len(origin['openings']) == profile['reference_openings']
        targets = set()
        for point in (wide, pinhole):
            hit = locate_anchor(data, puw.quantity(point, 'nm'), backend=backend)
            assert hit['hull'] == 'boundary'
            assert (hit['fit'] == 'free') == point_is_free(model, point)
            if point == pinhole and radius == 1.4:
                assert hit['fit'] == 'overlap' and hit['openings'] is None
                continue
            assert (hit['fit'], hit['component_id']) == ('free', origin['component_id'])
            (target,) = [
                opening['id']
                for opening in origin['openings']
                if set(opening['patch_ids']).intersection(hit['patch_ids'])
            ]
            targets.add(target)
        assert targets == {opening['id'] for opening in origin['openings']}
        axis = named['small_cap_axis']
        assert axis['point_state'] == 'blocked'
        nominal = locate_anchor(
            data, puw.quantity(decode_point(axis['point']), 'nm'), backend=backend
        )
        assert nominal['access'] == 'excluded'


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_thin_tube_midpoint_loses_both_exits_and_keeps_its_own_enclosed_region(backend):
    receipt = catalog_topology.read_reference('thin_tube_r35')
    profiles = {p['probe_angstroms']: p for p in receipt['profiles']}
    open_profile, sealed_profile = profiles[1.4], profiles[1.7]
    names = ('axis_center', 'lower_end', 'upper_end')
    points = [
        decode_point(open_profile['named_points'][name]['point']) for name in names
    ]
    assert points == [
        decode_point(sealed_profile['named_points'][name]['point']) for name in names
    ]
    witnesses = {
        r['region_id']: decode_point(r['representative_nm'])
        for r in sealed_profile['regions']
    }
    assert len(witnesses) == 4
    open_data = catalog_topology.run('thin_tube_r35', 1.4, backend=backend).dfnd
    closed_data = open_data.at_probe(
        puw.quantity(float(decode_scalar(sealed_profile['probe_nm'])), 'nm'),
        backend=backend,
    )
    assert open_data.network is closed_data.network
    for data, profile, axis_open in (
        (open_data, open_profile, True),
        (closed_data, sealed_profile, False),
    ):
        model = catalog_topology._received_model(data, receipt['pdb_sha256'])
        assert model.digest == profile['input_box_model_sha256']
        assert segment_is_free(model, points[1], points[2]) is axis_open
        assert profile['checked_paths']['axial_route']['segments_clear'] == [axis_open]

        def locate(point):
            return locate_anchor(data, puw.quantity(point, 'nm'), backend=backend)

        middle, lower, upper = map(locate, points)
        assert (middle['hull'], middle['fit']) == ('interior', 'free')
        assert lower['hull'] == upper['hull'] == 'boundary'
        regions = {name: locate(p) for name, p in witnesses.items()}
        owners = {r['component_id'] for r in regions.values()}
        graph = data.dfn.region_graph
        assert owners == {c['id'] for c in graph['components']}
        assert len(owners) == profile['reference_regions']
        if axis_open:
            assert owners == {middle['component_id']}
            assert middle['access'] == 'open'
            ends = set()
            for end in (lower, upper):
                assert end['component_id'] == middle['component_id']
                (mouth,) = [
                    o['id']
                    for o in middle['openings']
                    if set(o['patch_ids']).intersection(end['patch_ids'])
                ]
                ends.add(mouth)
            assert (
                len(ends)
                == len(middle['openings'])
                == profile['reference_openings']
                == 2
            )
        else:
            ref_owner = profile['named_points']['axis_center']['region_id']
            assert regions[ref_owner]['component_id'] == middle['component_id']
            assert middle['access'] == 'enclosed' and middle['openings'] == []
            assert all(
                r['access'] == 'enclosed' and r['openings'] == []
                for r in regions.values()
            )
            assert lower['access'] == upper['access'] == 'excluded'
            assert graph['openings'] == []


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('probe, joined', [(1.0, True), (1.4, False)])
def test_gate_points_keep_both_incident_cells_and_the_actual_face_patch(
    backend, probe, joined, monkeypatch
):
    pdb = tpm.systems['separated_gates']['separated_gates.pdb']
    data = tpm.get_topography(
        str(pdb),
        method='dfnd',
        connectivity_policy='shared_faces',
        probe_radius=puw.quantity(probe, 'angstroms'),
        backend=backend,
        min_size=0,
    ).dfnd
    graph = data.dfn.region_graph
    owners = []
    for x, gate_atom in [(-4, 2), (4, 4)]:
        point = puw.quantity([x, 0, 1], 'angstroms')
        result = locate_anchor(data, point, backend=backend)
        assert (result['hull'], result['fit'], result['access']) == (
            'interior',
            'free',
            'open',
        )
        assert len(result['tetrahedron_ids']) == len(result['region_ids']) == 2
        (patch,) = (graph['patches'][p] for p in result['patch_ids'])
        assert patch['atom_indices'] == [0, 1, gate_atom]
        assert set(patch['region_ids']) == set(result['region_ids'])
        assert set(result['tetrahedron_ids']) == {
            graph['nodes'][r]['tetrahedron_id'] for r in result['region_ids']
        }
        assert len(result['openings']) == 1
        owners.append((result['component_id'], result['openings'][0]['id']))
    assert (owners[0][0] == owners[1][0]) is joined
    assert (owners[0][1] == owners[1][1]) is joined
    monkeypatch.setitem(graph, 'cells', list(reversed(graph['cells'])))
    again = locate_anchor(data, point, backend=backend)
    assert all(
        again[k] == result[k]
        for k in (
            'component_id',
            'region_ids',
            'patch_ids',
            'tetrahedron_ids',
            'openings',
        )
    )
    # Strictly inside B, away from either gate, the same four atoms can
    # still lead to different finite components.
    hull_patches = []
    for x, (owner, _) in zip((-4, 4), owners, strict=True):
        inside = locate_anchor(
            data, puw.quantity([x, 0, 1.5], 'angstroms'), backend=backend
        )
        assert inside['component_id'] == owner and inside['patch_ids'] == []
        (tid,) = inside['tetrahedron_ids']
        assert sorted(data.network.tetra_atoms[tid]) == [0, 1, 2, 4]
        # On the edge between the two upper carbons, x = 0 has limiting
        # clearance sqrt(8) - 1.70 Å. Check the two sides of the same face.
        # Construct the edge from the received atom positions. Converting
        # the nominal Å values separately can move the center one ulp inward.
        weight = Fraction(x + 8, 16)
        a, b = data.network.atom_coords[[2, 4]]
        on_edge = [
            (1 - weight) * Fraction(v) + weight * Fraction(w)
            for v, w in zip(a, b, strict=True)
        ]
        edge = locate_anchor(data, puw.quantity(on_edge, 'nm'), backend=backend)
        just_inside = list(on_edge)
        just_inside[2] = Fraction(np.nextafter(float(on_edge[2]), 0))
        interior = locate_anchor(data, puw.quantity(just_inside, 'nm'), backend=backend)
        assert (interior['hull'], interior['patch_ids']) == ('interior', [])
        assert (edge['hull'], edge['component_id']) == ('boundary', owner)
        by_face = {
            tuple(graph['patches'][j]['atom_indices']): j for j in edge['patch_ids']
        }
        assert set(by_face) == {(0, 2, 4), (1, 2, 4)}
        hull_patches.append(by_face)
    for face, pid in hull_patches[0].items():
        assert (pid == hull_patches[1][face]) is joined


def test_hull_edge_contact_outside_and_missing_evidence(monkeypatch):
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity([[0, 0, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2]], 'nm'),
        puw.quantity([0.25] * 4, 'nm'),
        atom_indices=[13, 3, 22, 7],
    )
    query = DFNDQuery(probe_radius=0.25, connectivity_policy='shared_faces')
    data = DFNDData(network, network.get_topography(query=query))
    for x, hull, fit, access in [
        (0.25, 'boundary', 'overlap', 'excluded'),
        (0.5, 'boundary', 'contact', 'excluded'),
        (np.nextafter(0.5, 1), 'boundary', 'free', 'open'),
        (3.0, 'outside', 'free', 'outside'),
        (-0.125, 'outside', 'overlap', 'outside'),
    ]:
        result = locate_anchor(data, puw.quantity([x, 0, 0], 'nm'))
        assert (result['hull'], result['fit'], result['access']) == (hull, fit, access)
        assert result['structure_index'] is None
        if access == 'open':
            graph = data.dfn.region_graph
            assert {
                tuple(graph['patches'][j]['atom_indices']) for j in result['patch_ids']
            } == {
                (3, 7, 13),
                (3, 13, 22),
            }
        else:
            assert result['openings'] is None and not result['region_ids']
    # A scientific negative requires an assigned component. Missing local evidence
    # cannot turn a free anchor into an enclosed one.
    center = puw.quantity(np.array([Fraction(2, 3)] * 3), 'nm')
    with puw.context(standard_units=['pm', 'fs']):
        on_face = locate_anchor(data, center)
        assert on_face['hull'] == 'boundary' and len(on_face['patch_ids']) == 1
        assert on_face['anchor_nm'] == ['2/3'] * 3
    monkeypatch.setitem(data.dfn.region_graph['cells'][0], 'region_ids', [])
    unknown = locate_anchor(data, puw.quantity([1, 0, 0], 'nm'))
    assert (unknown['fit'], unknown['access'], unknown['openings']) == (
        'free',
        'unresolved',
        None,
    )


def test_fifth_atom_can_exclude_a_center_inside_a_different_tetrahedron():
    xyz = [[0, 0, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2], [0, 0, -1]]
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(xyz, 'nm'),
        puw.quantity([0.125] * 4 + [2], 'nm'),
    )
    query = DFNDQuery(probe_radius=0.125, connectivity_policy='shared_faces')
    data = DFNDData(network, network.get_topography(query=query))
    point = np.array([0.5, 0.5, 0.25])
    result = locate_anchor(data, puw.quantity(point, 'nm'))
    (tid,) = result['tetrahedron_ids']
    assert sorted(network.tetra_atoms[tid]) == [0, 1, 2, 3]
    assert min(np.linalg.norm(xyz[:4] - point, axis=1)) > 0.25
    assert np.linalg.norm(xyz[4] - point) < 2.125
    assert (result['hull'], result['fit'], result['access']) == (
        'interior',
        'overlap',
        'excluded',
    )


def test_anchor_requires_a_strict_result_and_a_finite_length_vector():
    pdb = str(tpm.systems['separated_gates']['separated_gates.pdb'])
    data = tpm.get_topography(
        pdb, method='dfnd', connectivity_policy='local_capacity'
    ).dfnd
    with pytest.raises(ValueError, match='shared_faces'):
        locate_anchor(data, puw.quantity([0, 0, 0], 'nm'))
    strict = data.at_probe(
        puw.quantity(1.4, 'angstroms'), connectivity_policy='shared_faces'
    )
    for invalid in (
        [0, 0, 0],
        puw.quantity([[0, 0, 0]], 'nm'),
        puw.quantity([1, 2, 3], 'ps'),
        puw.quantity([0, np.inf, 0], 'nm'),
        puw.quantity([True] * 3, 'angstroms'),
    ):
        with pytest.raises(ValueError, match='[Aa]nchor'):
            locate_anchor(strict, invalid)


def test_completed_anchor_credits_dfnd_and_reuses_the_existing_mesh():
    ackredit = pytest.importorskip('ackredit')
    pdb = str(tpm.systems['separated_gates']['separated_gates.pdb'])
    data = tpm.get_topography(
        pdb, method='dfnd', connectivity_policy='shared_faces'
    ).dfnd
    with ackredit.session('anchored-access'):
        found = locate_anchor(data, puw.quantity([-4, 0, 1], 'angstroms'))
        saved = tpm.get_attribution(found)
        assert saved['status'] == 'recorded'
        mesh_refs = [
            r
            for r in saved['references']
            if r['item']['id'] == 'doi:10.1145/235815.235821'
        ]
        assert mesh_refs and all(r['roles'] == ['reused_result'] for r in mesh_refs)
        assert any(r['target'].endswith('locate_anchor') for r in saved['references'])
