"""Independent region and aperture checks for the 2PK4 comparison."""

import json
from fractions import Fraction as F
from types import SimpleNamespace

import numpy as np
import pytest

from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.power_contracts import PowerLimits
from devtools.reference_validator.verify.power_cells import check


def test_molecular_limits_are_explicit_bounded_and_leave_the_defaults_intact():
    with pytest.raises(ValueError):
        HullLimits(max_centers=745, max_triangular_facets=92)
    with pytest.raises(ValueError):
        PowerLimits(max_atoms=745)
    from dataclasses import replace

    from devtools.benchlab.molecular_topology_audit import HULL, POWER

    assert HULL.max_centers == POWER.max_atoms == 745
    for size in (746, True):
        with pytest.raises(ValueError):
            replace(HULL, max_centers=size)
        with pytest.raises(ValueError):
            replace(POWER, max_atoms=size)
    with pytest.raises(ValueError):
        replace(POWER, max_clip_steps=655361)
    assert POWER.max_support_planes == PowerLimits().max_support_planes
    assert POWER.max_vertices_per_cell == PowerLimits().max_vertices_per_cell


def test_mixed_radii_proposal_matches_independent_full_clipping():
    from devtools.benchlab.shell_proposal import propose, propose_weighted

    model = Model.from_spheres(
        [(0, 0, 0), (0, 2, 0), (2, 0, 0), (0, 0, 2)],
        [F(1, 2), F(2, 3), F(3, 5), F(5, 7)],
        F(1, 3),
        domain=Box(point((0, 0, 0)), point((2, 2, 2))),
    ).with_center_hull()
    with pytest.raises(ValueError):
        propose(model)
    proof = propose_weighted(model)
    assert proof == topology_certificate(model)
    assert check(model, proof)['topology_complete']
    proof['cells'][0]['vertices'].pop()
    with pytest.raises(ValueError, match='inventory'):
        check(model, proof)


def test_carrier_boundary_excludes_the_internal_face_and_detects_overlap():
    from devtools.benchlab.carrier_boundary import boundaries, restrict
    from devtools.reference_validator.verify.power_cells import _check_with_geometry

    model = Model.from_spheres(
        [(0, 0, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2), (0, 0, -2), (1, 1, 1)],
        [F(1, 10)] * 6,
        F(1, 10),
        domain=Box(point((-1, -1, -3)), point((3, 3, 3))),
    )
    first = (0, 1, 2, 3)
    with pytest.raises(ValueError, match='common'):
        boundaries(model, [first, (0, 1, 2, 5)])
    _, cells = _check_with_geometry(model, topology_certificate(model))
    local = restrict(model, cells, [first, (0, 1, 2, 4)])
    assert len(local['regions']) == len(local['openings']) == 1
    assert len(local['openings'][0]['faces']) == 6
    assert (0, 1, 2) not in local['openings'][0]['faces']


def test_assignment_requires_a_free_bridge_on_the_requested_surface():
    from devtools.benchlab.carrier_boundary import ReferenceMap

    model = Model.from_spheres(
        [(0, 0, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2)],
        [F(1, 4)] * 4,
        F(1, 4),
        domain=Box(point((0, 0, 0)), point((2, 2, 2))),
    ).with_center_hull()
    checked = check(model, topology_certificate(model))
    lookup = ReferenceMap(model, checked)
    assert lookup.locate(point((1, 0, 0)), surface=True)[:2] == ('REG-1', 'PATCH-1')
    with pytest.raises(ValueError, match='hull'):
        lookup.locate(point((F(1, 2),) * 3), surface=True)
    with pytest.raises(ValueError, match='hull'):
        lookup.locate(point((1, 1, 1)))
    with pytest.raises(ValueError, match='bridge'):
        lookup.locate(point((0, 0, 0)))


def test_receiver_must_retain_all_sites_in_order_with_the_same_expanded_radii():
    from devtools.benchlab.molecular_topology_audit import _match_input

    model = Model.from_spheres(
        [(0, 0, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2)],
        [0.17, 0.152, 0.155, 0.18],
        0.14,
        domain=Box(point((0, 0, 0)), point((2, 2, 2))),
    )
    ids = np.arange(4)
    xyz = np.array([a.center for a in model.atoms], float) * 10
    radii = np.array([float(a.radius) for a in model.atoms]) * 10 + 0.14 * 10
    geometry = SimpleNamespace(
        atom_indices_map=ids,
        atom_coordinates=xyz,
        atom_radii=radii,
        solvent_radius=0.14 * 10,
        mesh=SimpleNamespace(simplex_atom_indices=ids[None]),
        spectrum_decimals=5,
    )
    assert _match_input(model, geometry)['matched_sites'] == 4
    for name, value in (
        ('atom_indices_map', ids[::-1]),
        ('atom_coordinates', np.nextafter(xyz, 100)),
        ('atom_radii', np.nextafter(radii, 100)),
        ('solvent_radius', 1.5),
        ('mesh', SimpleNamespace(simplex_atom_indices=ids[:3])),
    ):
        changed = SimpleNamespace(**(vars(geometry) | {name: value}))
        with pytest.raises(ValueError, match='OpenCASTp'):
            _match_input(model, changed)


def test_triangle_cover_requires_proof_on_the_interior_too():
    from devtools.benchlab.carrier_boundary import cover_triangle

    model = Model.from_spheres(
        [(0, 0, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2)],
        [F(1, 10)] * 4,
        F(2),
        domain=Box(point((0, 0, 0)), point((2, 2, 2))),
    )
    assert cover_triangle(model, (0, 1, 2), F(3, 2)) > 1
    with pytest.raises(ValueError, match='cover'):
        cover_triangle(model, (0, 1, 2), F(1, 10))


def test_shared_cut_of_the_two_openings_in_the_single_2pk4_tetrahedron():
    from devtools.benchlab.molecular_topology_audit import RECEIPTS, ROOT

    row = json.loads((ROOT / RECEIPTS['deposited']).read_text())
    assert row['reference']['regions'] == 16
    assert row['reference']['openings'] == 13
    assert sum(r['node_count'] for r in row['assignment']) == 692
    assert sum(r['patch_count'] for r in row['assignment']) == 108
    channels = [r for r in row['local'] if 'channel' in r['source_id']]
    assert len(channels) == 3
    assert sorted(len(r['observed']) for r in channels) == [2, 2, 3]
    assert {r['global_feature'] for r in channels} == {'POC-1'}
    single = next(r for r in channels if len(r['cells']) == 1)
    assert single['water_indices'] == [651, 669, 727, 732]
    assert single['observed'] == single['reported']
    assert len(row['local']) == 19
    for feature in row['local']:
        assert feature['observed'] == feature['dfnd_on_local_boundary']
        assert len(feature['observed']) == len(feature['reported'])


def test_protein_exterior_assignments_and_held_out_ligand_positions():
    from devtools.benchlab.molecular_topology_audit import RECEIPTS, ROOT

    row = json.loads((ROOT / RECEIPTS['protein']).read_text())
    trace = row['protein_trace']
    assert trace['weighted_tetrahedra'] == 4045
    assert trace['exterior'] == 989
    assert trace['retained'] == 49
    assert trace['base_complex'] == 3007
    regions = trace['regions']
    assert len(regions) == 20
    outside = {r for r, stats in regions.items() if not stats['reported']}
    assert outside == {'POC-2'} | {f'POC-{i}' for i in range(5, 15)}
    assert all(regions[r]['exterior_cells'] > 0 for r in outside)
    assert regions['POC-2']['exterior_cells'] == 68
    assert regions['POC-2']['free_pieces'] == 69
    positions = trace['ligand_positions']
    assert len(positions) == 9
    free = [p for p in positions if p['owner'] == 'POC-2']
    assert {p['atom_name'] for p in free} == {'C1', 'C2', 'C3', 'C4', 'C6'}
    assert all(p['provider_roles'] == ['exterior'] for p in free)
    assert sum(p['owner'] is None for p in positions) == 4


@pytest.mark.parametrize(
    'case,n,open_count,sealed,local,blocked',
    [
        ('deposited', 745, 13, 3, 19, 13),
        ('no_water', 639, 15, 6, 9, 5),
        ('protein', 630, 14, 6, 9, 5),
        ('protein_protor', 630, 10, 4, 7, 5),
        ('protein_castp3', 630, 10, 4, 7, 5),
    ],
)
def test_same_preparation_per_pair_and_same_mouth_groups_after_clipping(
    case, n, open_count, sealed, local, blocked
):
    from devtools.benchlab.molecular_topology_audit import RECEIPTS, ROOT

    row = json.loads((ROOT / RECEIPTS[case]).read_text())
    assert row['selected_atoms'] == row['opencastp']['matched_sites'] == n
    assert len(row['assignment']) == row['reference']['regions'] == open_count + sealed
    assert sum(bool(r['openings']) for r in row['assignment']) == open_count
    assert row['reference']['openings'] == open_count
    assert len(row['local']) == local
    assert len(row['covered_at_1_39_A']) == blocked
    closed = {tuple(r['triangle']) for r in row['covered_at_1_39_A']}
    assert all(r['leaves'] > 0 for r in row['covered_at_1_39_A'])
    for f in row['local']:
        if case != 'deposited':
            assert not f['water_indices'] and 'channel' not in f['source_id']
        groups = sorted(
            [[t for t in mouth if tuple(t) not in closed] for mouth in f['reported']]
        )
        assert groups == f['observed'] == f['dfnd_on_local_boundary']


def test_both_opencastp_policies_run_on_the_same_630_sites_in_each_pair():
    from devtools.benchlab.molecular_topology_audit import RECEIPTS, ROOT

    records = [
        json.loads((ROOT / RECEIPTS[k]).read_text())
        for k in ('protein', 'protein_protor', 'protein_castp3')
    ]
    assert len({r['input_arrays_sha256'] for r in records}) == 3
    assert len({r['coordinates_and_ids_sha256'] for r in records}) == 1
    for row in records:
        compat = row['compatibility']
        assert compat['matched_sites'] == row['opencastp']['matched_sites'] == 630
        assert compat['input_arrays_sha256'] == row['input_arrays_sha256']
        assert (
            row['reverse_check']['free_vertices'] == row['reference']['free_vertices']
        )
        assert row['reverse_check']['free_midpoints'] == row['reference']['free_edges']
        original = {f['source_id']: f['global_feature'] for f in row['local']}
        assert {
            f['source_id']: f['global_feature'] for f in compat['local']
        } == original
        assert (
            len({v for v in original.values() if v.startswith('VOI-')})
            == row['reference']['regions'] - row['reference']['openings']
        )
        pockets = [original[f'opencastp:pocket:{i}'] for i in (1, 2, 3)]
        assert pockets == [
            'POC-3',
            'POC-4',
            'POC-1' if row['radii'] == 'vdw' else 'POC-3',
        ]
        assert all(
            f['dfnd_on_local_boundary'] == f['observed'] for f in compat['local']
        )
        for arm in (row, compat):
            if row['radii'] != 'vdw':
                route = arm['protein_trace']['connector']
                assert route['direct']['limit_A'][1] < 1.4
                assert route['detour']['limit_A'][0] > 1.61
                assert route['provider_roles'] == [
                    ['opencastp:pocket:1'],
                    ['exterior'],
                    ['opencastp:pocket:3'],
                ]
                assert route['owners'] == ['POC-3'] * 3
            positions = arm['protein_trace']['ligand_positions']
            assert {p['owner'] for p in positions} == {None, 'POC-2'}
            assert all(
                p['provider_roles'] == ['exterior'] for p in positions if p['owner']
            )
    archived = records[-1]['compatibility']['archive_matches']
    assert set(archived) == {'CASTp_3.0_server', 'CASTpFold_server'}
    assert all(r['matched_rows'] == 7 for r in archived.values())


def test_recover_every_site_and_check_the_connector_without_either_engine():
    from devtools.benchlab.carrier_boundary import cover_triangle
    from devtools.benchlab.molecular_probe_sites import atom_axis
    from devtools.benchlab.molecular_topology_audit import HULL, RECEIPTS, ROOT
    from devtools.benchlab.provider_molecular_panel import DATA, _archive_pdb
    from devtools.benchlab.static_molecular_panel import _xyz, arrays_digest
    from devtools.reference_validator.verify.geometry import segment_is_free

    atoms = atom_axis(_archive_pdb(DATA / 'CASTpFold_server/2pk4.zip'))
    coords = np.array([[float(a[i : i + 8]) for i in (30, 38, 46)] for a in atoms]) / 10
    for name, filename in RECEIPTS.items():
        row = json.loads((ROOT / filename).read_text())
        n = row['selected_atoms']
        inputs = SimpleNamespace(
            atom_coords=coords[:n],
            atom_indices_map=np.arange(n),
            atom_radii=np.array(row['radii_nm']),
        )
        assert inputs.atom_radii.shape == (n,)
        assert arrays_digest(inputs) == row['input_arrays_sha256']
        assert row['input_arrays_sha256'] == row['opencastp']['input_arrays_sha256']
        if name not in ('protein_protor', 'protein_castp3'):
            continue
        model = Model.from_spheres(
            inputs.atom_coords.tolist(),
            inputs.atom_radii.tolist(),
            F(row['probe_nm']),
            domain=Box(
                point(coords[:n].min(axis=0).tolist()),
                point(coords[:n].max(axis=0).tolist()),
            ),
        ).with_center_hull(hull_limits=HULL)
        start, turn, end = map(_xyz, row['protein_trace']['connector']['points_nm'])
        assert not segment_is_free(model, start, end)
        assert segment_is_free(model, start, turn)
        assert segment_is_free(model, turn, end)
        compat = row['compatibility']
        covered = {
            tuple(c['triangle']): c['leaves'] for c in compat['covered_at_1_39_A']
        }
        assert len(covered) == 4
        for triangle, leaves in covered.items():
            assert cover_triangle(model, triangle, F(139, 1000)) == leaves
        mouths = [m for f in compat['local'] for m in f['reported']]
        assert sorted(map(len, mouths)) == [2, 3, 4]
        for feature in compat['local']:
            remaining = [
                [face for face in mouth if tuple(face) not in covered]
                for mouth in feature['reported']
            ]
            assert remaining == feature['observed'] == feature['dfnd_on_local_boundary']
