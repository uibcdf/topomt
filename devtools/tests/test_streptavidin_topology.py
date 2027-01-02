"""Checks on the protein-only 1STP input, probe and local mouth surfaces."""

import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from types import SimpleNamespace

import numpy as np
import pytest

from devtools.reference_validator.model import Box, Model, point


def _triangle(extra=False):
    # The whole 3-4-5 triangle is covered at r = 1.5. The last point
    # to disappear is the midpoint of the hypotenuse.
    centers: list[tuple] = [(0, 0, 0), (3, 0, 0), (0, 4, 0)]
    if extra:
        centers.append((F(3, 2), 2, F(1, 4)))
    return Model.from_spheres(
        centers,
        [1] * len(centers),
        F(7, 5),
        domain=Box(point((-1, -1, -1)), point((4, 5, 1))),
    )


def test_complete_mouth_triangle_including_exact_contact_and_remote_obstacles():
    from devtools.benchlab.molecular_aperture import face_witness

    face = (0, 1, 2)
    model = _triangle()
    assert face_witness(model, face, model.probe) == point((F(3, 2), 2, 0))
    assert face_witness(model, face, F(3, 2)) is None
    assert face_witness(_triangle(extra=True), face, model.probe) is None
    with pytest.raises(ValueError):
        face_witness(model, (0, 1, 1), model.probe)


def test_unequal_radii_shift_the_clearance_limit():
    from devtools.benchlab.molecular_aperture import face_interval

    model = _triangle()
    assert face_interval(model, (0, 1, 2)) == [14.999999, 15.0]
    a, b, c = model.atoms
    shifted = replace(model, atoms=(a, replace(b, radius=F(6, 5)), c))
    assert face_interval(shifted, (2, 0, 1))[1] < 15


def test_biotin_queries_retain_the_source_axis_and_exclude_waters():
    from devtools.benchlab.molecular_probe_sites import atom_axis
    from devtools.benchlab.molecular_topology_audit import (
        STP_HULL,
        STP_POWER,
        _biotin_control,
    )
    from devtools.benchlab.provider_molecular_panel import DATA, _archive_pdb

    rows = atom_axis(_archive_pdb(DATA / 'CASTpFold_server/1stp.zip'))
    cut = _biotin_control(rows)
    assert len(cut['positions']) == 16
    assert [p['source_atom_index'] for p in cut['positions']] == list(range(901, 917))
    assert cut['positions'][0]['atom_name'] == 'C11'
    assert list(map(F, cut['positions'][0]['position_nm'])) == [
        F(x / 10) for x in (9.051, 4.576, -14.459)
    ]
    with pytest.raises(ValueError):
        _biotin_control(rows[:901] + rows[902:])
    with pytest.raises(ValueError):
        replace(STP_HULL, max_centers=902)
    with pytest.raises(ValueError):
        replace(STP_POWER, max_atoms=902)


def _record(profile):
    from devtools.benchlab.molecular_topology_audit import MOLECULAR, RECEIPTS

    return json.loads((MOLECULAR / '1stp' / RECEIPTS[profile]).read_text())


def _protein(row):
    from devtools.benchlab.molecular_probe_sites import atom_axis
    from devtools.benchlab.provider_molecular_panel import DATA, _archive_pdb
    from devtools.benchlab.static_molecular_panel import arrays_digest

    source = _archive_pdb(DATA / 'CASTpFold_server/1stp.zip')
    assert sha256(source).hexdigest() == row['pdb_sha256']
    axis = atom_axis(source)
    coords = (
        np.array([[float(a[j : j + 8]) for j in (30, 38, 46)] for a in axis[:901]]) / 10
    )
    inputs = SimpleNamespace(
        atom_coords=coords,
        atom_indices_map=np.arange(901),
        atom_radii=np.array(row['radii_nm']),
    )
    assert inputs.atom_radii.shape == (901,)
    assert arrays_digest(inputs) == row['input_arrays_sha256']
    return Model.from_spheres(
        coords.tolist(),
        row['radii_nm'],
        F(row['probe_nm']),
        domain=Box(
            point(coords.min(axis=0).tolist()), point(coords.max(axis=0).tolist())
        ),
    )


def test_paired_profiles_and_archive_membership():
    from devtools.benchlab.molecular_topology_audit import PROFILES

    rows = [_record(profile) for profile in PROFILES]
    assert len({r['coordinates_and_ids_sha256'] for r in rows}) == 1
    assert len({r['input_arrays_sha256'] for r in rows}) == 3
    for row in rows:
        assert row['selected_atoms'] == 901
        assert row['probe_nm'] == rows[0]['probe_nm']
        assert row['reference']['regions'] == len(row['assignment']) == 10
        assert row['reference']['openings'] == 7
        assert len({r['region'] for r in row['assignment']}) == 10
        assert (
            sorted(len(r['openings']) for r in row['assignment']) == [0] * 3 + [1] * 7
        )
        assert sum(r['node_count'] for r in row['assignment']) == row['checked_nodes']
        assert (
            row['reverse_check']['free_vertices'] == row['reference']['free_vertices']
        )
        assert row['reverse_check']['free_midpoints'] == row['reference']['free_edges']
        for arm in (row['opencastp'], row['compatibility']):
            assert arm['input_arrays_sha256'] == row['input_arrays_sha256']
            assert arm['matched_sites'] == 901
            assert arm['probe_A'] == 1.4
    archives = _record('protein_castp3')['compatibility']['archive_matches']
    assert set(archives) == {'CASTpFold_server', 'CASTp_3.0_server'}
    assert all(r['matched_rows'] == 9 for r in archives.values())


@pytest.mark.parametrize('profile', ['protein_castp3', 'protein_protor', 'protein'])
def test_physical_mouth_groups_and_held_out_biotin(profile):
    from devtools.benchlab.folded_course_transfer import triangle_distance2
    from devtools.benchlab.molecular_aperture import face_witness
    from devtools.benchlab.static_molecular_panel import _xyz
    from devtools.reference_validator.verify.geometry import point_is_free

    row = _record(profile)
    model = _protein(row)
    elemental = profile == 'protein'
    expected_blocked = {'O11', 'N1', 'O3'} if elemental else {'O11', 'O12', 'N1', 'O3'}
    queries = row['biotin_queries']
    assert [q['source_atom_index'] for q in queries] == list(range(901, 917))
    assert {
        q['atom_name']
        for q in queries
        if not point_is_free(model, _xyz(q['position_nm']))
    } == expected_blocked
    for arm in (row, row['compatibility']):
        trace = arm['protein_trace']
        positions = trace['ligand_positions']
        assert [p['source_atom_index'] for p in positions] == list(range(901, 917))
        assert {
            p['atom_name'] for p in positions if p['owner'] is None
        } == expected_blocked
        for p in positions:
            if p['owner'] is not None:
                assert p['owner'] == 'POC-1'
                role = 'channel:1' if elemental else 'pocket:1'
                assert p['provider_roles'] == (
                    ['exterior'] if p['atom_name'] == 'O12' else ['opencastp:' + role]
                )
        assert {
            r['global_feature'] for r in arm['local'] if ':void:' in r['source_id']
        } == {'VOI-1', 'VOI-2', 'VOI-3'}
        faces = arm['mouth_triangles']
        closed = {tuple(t) for t in faces['covered']}
        for triangle in closed:
            assert face_witness(model, triangle, model.probe) is None
        for entry in faces['free']:
            witness = _xyz(entry['witness_nm'])
            corners = [model.atoms[i].center for i in entry['triangle']]
            assert triangle_distance2(witness, *corners) == 0
            assert point_is_free(model, witness)
        assert len(arm['local']) == (12 if elemental else 9)
        assert sum(':pocket:' in r['source_id'] for r in arm['local']) == (
            7 if elemental else 5
        )
        if not elemental:
            assert {
                r['global_feature']
                for r in arm['local']
                if ':void:' not in r['source_id']
            } == {'POC-1'}
            assert {
                fid
                for fid, region in trace['regions'].items()
                if not region['reported']
            } == {f'POC-{i}' for i in range(2, 8)}
        for r in arm['local']:
            assert not r['water_indices']
            assert r['observed'] == r['dfnd_on_local_boundary']
            assert (
                sorted(
                    [[t for t in m if tuple(t) not in closed] for m in r['reported']]
                )
                == r['observed']
            )
        assert len([r for r in arm['local'] if ':channel:' in r['source_id']]) == (
            2 if elemental else 1
        )
    for record in row['face_limits']:
        triangle = tuple(record['triangle'])
        low, high = (F(str(x)) / 10 for x in record['limit_A'])
        assert high - low == F(1, 10_000_000)
        assert face_witness(model, triangle, low) is not None
        assert face_witness(model, triangle, high) is None


def test_two_local_mouths_can_share_one_global_exit():
    from devtools.benchlab.molecular_topology_audit import PROFILES
    from devtools.reference_validator.verify.polytope import _cross, _dot

    def subtract(a, b):
        return tuple(x - y for x, y in zip(a, b, strict=True))

    for profile in PROFILES:
        row = _record(profile)
        model = _protein(row)
        gate = [98, 710, 858]
        limits = {tuple(r['triangle']): r['limit_A'] for r in row['face_limits']}
        expected = {
            'protein': [1.417263, 1.417264],
            'protein_protor': [1.327540, 1.327541],
            'protein_castp3': [1.330705, 1.330706],
        }
        assert limits[tuple(gate)] == expected[profile]
        if profile != 'protein':
            assert limits[846, 854, 865] == [1.397511, 1.397512]
        (parent,) = [r for r in row['assignment'] if r['feature'] == 'POC-1']
        assert len(parent['openings']) == 1
        for arm in (row, row['compatibility']):
            channels = [f for f in arm['local'] if ':channel:' in f['source_id']]
            kind = 'channel' if profile == 'protein' else 'pocket'
            (site,) = [
                f for f in arm['local'] if f['source_id'] == f'opencastp:{kind}:1'
            ]
            assert sum(set(gate) <= set(cell) for cell in site['cells']) == 1
            assert ([gate] in site['observed']) == (profile == 'protein')
            for channel in channels:
                assert channel['global_feature'] == parent['feature']
                assert len(channel['observed']) == 2
                for group in channel['reported']:
                    for face in group:
                        a, b, c = [model.atoms[i].center for i in face]
                        n = _cross(subtract(b, a), subtract(c, a))
                        h = _dot(n, a)
                        assert any(_dot(n, v.center) < h for v in model.atoms)
                        assert any(_dot(n, v.center) > h for v in model.atoms)


def test_oxygen_fit_at_biotin_depends_on_the_asn49_nitrogen():
    from devtools.benchlab.static_molecular_panel import _xyz, clearance

    for name, expected in (
        ('protein', [1.401855, 1.401856]),
        ('protein_protor', [1.311855, 1.311856]),
        ('protein_castp3', [1.311855, 1.311856]),
    ):
        row = _record(name)
        (q,) = [p for p in row['biotin_queries'] if p['atom_name'] == 'O12']
        result = clearance(_protein(row), [_xyz(q['position_nm'])])
        assert result['limiting_candidates'] == [250]
        assert result['limit_A'] == expected
