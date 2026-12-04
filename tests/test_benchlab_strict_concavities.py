"""Check strict concavity types and opening ownership on frozen BenchLab inputs."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from zipfile import ZipFile

import molsysmt as msm
import numpy as np
import pytest

import topomt as tpm
from devtools.benchlab.tube_shared_faces import _fixture as tube_fixture
from devtools.reference_validator.model import (
    Atom,
    Box,
    Model,
    Tetrahedron,
    decode_point,
    decode_scalar,
    record_digest,
)
from devtools.reference_validator.verify.geometry import (
    contains,
    point_is_free,
    segment_is_free,
)
from tests.test_benchlab_public_topography import ROOT, molecular_input
from topomt import pyunitwizard as puw
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
from topomt.features import Channel, Mouth, Pocket, Void

TOPOLOGY_RECEIPTS = (
    ROOT.parents[3] / 'devguide/evidence/reference_validator_remaining_topology_v1'
)
FEATURE_CLASSES = {'channel': Channel, 'pocket': Pocket, 'void': Void}


def read_reference(case, profile):
    artifacts = ROOT / 'artifacts'
    if case.startswith('straight_tube_'):
        capsule = artifacts / 'tube_reference_comparison_v1'
        summary = json.loads((capsule / 'summary.json').read_text())
        assert any(
            row['id'] == profile and row['tube'] == case for row in summary['profiles']
        )
        names = (
            f'outputs/{profile}/native/model.json',
            f'outputs/{profile}/reference/topology.json',
        )
    else:
        capsule = artifacts / 'reference_validator_edge_v1'
        summary = None
        names = (f'models/{case}/{profile}.json', f'verification/{case}/{profile}.json')
    with ZipFile(capsule / 'receiving.zip') as archive:
        members = (
            summary['members']
            if summary
            else json.loads(archive.read('MANIFEST.json'))['members']
        )
        payloads = [archive.read(name) for name in names]
        assert all(
            sha256(raw).hexdigest() == members[name]
            for name, raw in zip(names, payloads)
        )
    model, reference = map(json.loads, payloads)
    assert reference['topology_complete']
    assert reference['model_sha256'] == record_digest(model)
    return model, reference


def positive_rotation(points):
    """Apply a proper rotation by swapping axes and changing two signs exactly."""
    return points[..., [2, 0, 1]] * [-1, -1, 1]


def topology_receipt(case, profile):
    name = f'{case}_{profile}'
    directory = TOPOLOGY_RECEIPTS / case / profile / 'receiving' / name
    receipt = json.loads((directory / 'verification.json').read_text())
    assert receipt['verification_status'] == 'accepted' and receipt['topology_complete']
    return directory, receipt


def check_uniform_radius_increase(case, profile, model, reference, assigned):
    """Use the checked power skeleton to justify the received carbon radius."""
    directory, topology = topology_receipt(case, profile)
    certificate = json.loads((directory / 'certificate.json').read_text())
    assert record_digest(certificate) == topology['certificate_sha256']
    assert (
        certificate['model_sha256']
        == topology['model_sha256']
        == reference['model_sha256']
    )
    assert (topology['n_components'], topology['n_boundary_patches']) == (
        reference['n_components'],
        reference['n_boundary_patches'],
    )
    (original,) = {decode_scalar(a['radius']) for a in model['atoms']}
    (received,) = {Fraction(float(r)) for r in assigned}
    assert received >= original

    # Uniform expansion of equal radii preserves every power cell. A blocked
    # vertex or edge stays blocked. Check that every free one survives using
    # the closest atom certified for its cell. The box only encloses the hull
    # for these local clearance predicates.
    centers = {a['source_id']: decode_point(a['center']) for a in model['atoms']}
    axes = tuple(zip(*centers.values()))
    box = Box(tuple(map(min, axes)), tuple(map(max, axes)))
    probe = decode_scalar(model['probe'])
    for cell in certificate['cells']:
        if not cell['free_vertices']:
            continue
        i = cell['atom_id']
        obstacle = Model(
            (Atom(i, centers[i], received),), probe, box, model['source_sha256']
        )
        vertices = {j: decode_point(cell['vertices'][j]) for j in cell['free_vertices']}
        assert all(point_is_free(obstacle, point) for point in vertices.values())
        assert all(
            segment_is_free(obstacle, vertices[a], vertices[b])
            for a, b in cell['free_edges']
        )


def check_concavity(case, profile, kind, *, rotate=False):
    model, reference = read_reference(case, profile)
    if case.startswith('straight_tube_'):
        system, fixture, _ = tube_fixture({'tube': case})
        selection = fixture['source_atom_indices']
    else:
        system, selection, _, _, _ = molecular_input(case, coordinate_unit='nm')
    coordinates = np.asarray(
        [decode_point(a['center']) for a in model['atoms']], dtype=float
    )
    if rotate:
        positions = puw.get_value(msm.get(system, coordinates=True), to_unit='nm')
        msm.set(system, coordinates=puw.quantity(positive_rotation(positions), 'nm'))
        coordinates = positive_rotation(coordinates)
    query = DFNDQuery(
        probe_radius=float(decode_scalar(model['probe'])),
        connectivity_policy='shared_faces',
    )
    topo = tpm.get_topography(
        system, method='dfnd', selection=selection, query=query, min_size=0
    )
    network = topo.dfnd.network
    assert Fraction(topo.dfnd.dfn.query.probe_radius) == decode_scalar(model['probe'])
    np.testing.assert_array_equal(network.atom_indices_map, selection)
    np.testing.assert_array_equal(network.atom_coords, coordinates)
    if case.startswith('straight_tube_'):
        np.testing.assert_array_equal(
            network.atom_radii,
            [float(decode_scalar(a['radius'])) for a in model['atoms']],
        )
    else:
        check_uniform_radius_increase(
            case, profile, model, reference, network.atom_radii
        )
    graph = topo.dfnd.dfn.region_graph
    assert len(graph['components']) == reference['n_components']
    assert len(graph['openings']) == reference['n_boundary_patches']
    if kind is None:
        assert not graph['nodes'] and not topo.features
        solid = {c['tetrahedron_id'] for c in graph['cells'] if c['rule'] != 'flat'}
        assert Counter(
            i for bank in topo.dfnd.dfn.components.dry for i in bank.node_indices
        ) == Counter(solid)
        return

    assert len(graph['components']) == 1
    parents = [f for f in topo.values() if f.feature_type != 'mouth']
    assert len(parents) == 1
    parent = parents[0]
    assert type(parent) is FEATURE_CLASSES[kind]
    assert parent.feature_type == parent.classification['name'] == kind
    assert parent.classification['scope'] == 'topological_family'
    assert parent.region_ids == graph['components'][0]['region_ids']
    assert parent.component_key == graph['components'][0]['component_key']
    children = topo.children_of(parent.feature_id)
    assert children == {f for f in topo.values() if f.feature_type == 'mouth'}
    assert Counter(tuple(child.patch_ids) for child in children) == Counter(
        tuple(opening['patch_ids']) for opening in graph['openings']
    )
    assert all(
        isinstance(child, Mouth) and topo.parents_of(child.feature_id) == {parent}
        for child in children
    )
    if case == 'shell_with_opening' and kind == 'pocket':
        # The independently checked cap opening stays on the same source face.
        assert {
            tuple(graph['patches'][i]['atom_indices'])
            for i in next(iter(children)).patch_ids
        } == {(6, 7, 8)}


@pytest.mark.parametrize(
    ('case', 'profile', 'kind'),
    [
        ('closed_shell', 'profile_0', 'channel'),
        ('closed_shell', 'profile_2', 'void'),
        ('shell_with_opening', 'profile_0', 'pocket'),
        ('shell_with_opening', 'profile_1', 'void'),
        ('straight_tube_narrow_dense', 'narrow_1_4', 'channel'),
        ('straight_tube_narrow_dense', 'narrow_2_5', None),
        ('straight_tube_wide_sparse', 'wide_2_5', 'channel'),
        ('straight_tube_wide_sparse', 'wide_5_0', None),
    ],
)
def test_strict_concavities_reach_topography_with_their_openings(case, profile, kind):
    check_concavity(case, profile, kind)


def test_strict_pocket_retains_its_mouth_after_exact_rotation():
    check_concavity('shell_with_opening', 'profile_0', 'pocket', rotate=True)


def test_strict_dumbbell_keeps_openings_with_their_regions_after_row_reversal():
    model, reference = read_reference('dumbbell', 'profile_0')
    # Use the archived supplied radii. Argon assigned by the molecular receiver
    # has different binary64 radius values.
    atoms = model['atoms'][::-1]
    source_ids = [a['source_id'] for a in atoms]
    centers = {a['source_id']: decode_point(a['center']) for a in atoms}
    coordinates = [[float(v) for v in centers[i]] for i in source_ids]
    radii = [float(decode_scalar(a['radius'])) for a in atoms]
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(coordinates, 'nm'),
        puw.quantity(radii, 'nm'),
        atom_indices=source_ids,
    )
    np.testing.assert_array_equal(network.atom_indices_map, source_ids)
    np.testing.assert_array_equal(network.atom_coords, coordinates)
    np.testing.assert_array_equal(network.atom_radii, radii)
    query = DFNDQuery(
        probe_radius=float(decode_scalar(model['probe'])),
        connectivity_policy='shared_faces',
    )
    raw = network.get_topography(query=query, min_size=0)['raw']
    graph = raw['region_graph']
    assert len(graph['components']) == reference['n_components'] == 3
    assert len(graph['openings']) == reference['n_boundary_patches'] == 2
    assert Counter(c['family'] for c in raw['wet_components']) == {
        'pocket': 2,
        'void': 1,
    }

    _, topology = topology_receipt('dumbbell', 'profile_0')
    assert topology['model_sha256'] == reference['model_sha256']
    represented = set()
    components = {c['id']: c for c in graph['components']}
    for region in topology['regions']:
        witness = decode_point(region['representative'])
        owners = set()
        for cell in graph['cells']:
            if not cell['region_ids']:
                continue
            vertices = tuple(centers[i] for i in cell['atom_indices'])
            if contains(Tetrahedron(vertices), witness):
                # Each of these free reference witnesses lies in a tetrahedron
                # whose free set DFND maps to one local region.
                (node_id,) = cell['region_ids']
                owners.add(graph['nodes'][node_id]['component_id'])
        (owner,) = owners
        assert len(components[owner]['opening_ids']) == len(
            region['boundary_patch_ids']
        )
        represented.add(owner)
    assert represented == set(components)
