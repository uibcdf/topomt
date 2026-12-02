"""Six-carbon BenchLab controls for passage through two neighboring gates."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest
import pyunitwizard as puw

import topomt as tpm
from docs.content.benchlab.synthetic.separated_gates import study

CASE = Path(study.__file__).parent


def test_packaged_separated_gates(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    pdb = tpm.systems['separated_gates']['separated_gates.pdb']
    assert pdb == study.PDB
    assert pdb.is_relative_to(Path(tpm.__file__).parent / 'data/systems')
    assert tpm.systems.info['separated_gates']['provenance']
    _, coordinates, radii = study.load_input()
    np.testing.assert_allclose(radii, 1.7, rtol=0, atol=1e-14)
    np.testing.assert_allclose(
        coordinates,
        [(0, -2, 0), (0, 2, 0), (-8, 0, 2), (-8, 0, -2), (8, 0, 2), (8, 0, -2)],
        rtol=0,
        atol=1e-14,
    )


@pytest.mark.parametrize(('probe', 'count'), [(1.0, 1), (1.4, 2)])
def test_checked_regions_and_admitted_faces(probe, count):
    reference = study.reference(probe)
    assert {name: row['regions'] for name, row in reference.items()} == {
        'A': 1,
        'B': count,
        'C': 1,
        'D': count,
        'hull': count,
    }
    for name in ('B', 'hull'):
        assert reference[name]['gates_connected'] is (count == 1)
    native = study.native_result(probe)
    assert native['resident'] == dict.fromkeys('ABCD', True)
    assert native['permeable'] == {'AB': True, 'BC': True}
    assert native['families'] == ['percolating']
    assert native['boundary_status'] == 'resolved'
    assert native['hull_patches'] == reference['hull']['boundary_patches'] == count
    assert 'Percolating' in native['public_features']


def test_passage_changes_at_the_analytic_bound_under_a_different_unit_policy():
    with puw.context(standard_units=['pm', 'ps', 'radians']):
        _, xyz, radii = study.load_input()
        upper_midpoint = (xyz[2] + xyz[4]) / 2
        critical_radius = np.min(np.linalg.norm(xyz - upper_midpoint, axis=1) - radii)
        for offset, expected in ((-0.0001, True), (0.0001, False)):
            answer = study.reference(float(critical_radius + offset))
            assert answer['B']['gates_connected'] is expected
            assert answer['hull']['gates_connected'] is expected


def test_original_observations_are_bound_to_the_shared_input():
    evidence = json.loads(
        (CASE / 'artifacts/separated_gates_v1/original_runs.json').read_text()
    )
    digest = hashlib.sha256(study.PDB.read_bytes()).hexdigest()
    assert evidence['source_sha256'] == digest
    runs = evidence['observations']
    for profile in runs['OpenCASTp']['profiles']:
        assert [(v['pdb_serials'], v['mouths']) for v in profile['features']] == [
            ([1, 2, 3, 4], 1),
            ([1, 2, 5, 6], 1),
        ]
    alpha = runs['AlphaSpace2']
    assert len(alpha['original_pockets']) == 2
    assert alpha['topomt_visible_by_min_vertices'] == {'20': 0, '1': 2}
    assert (
        runs['Pocketeer']['output']['source_sha256']
        == runs['pyKVFinder']['source_sha256']
        == digest
    )
    assert runs['fpocket']['validated_pocket_count'] is None
    assert runs['pyCASTA']['pockets'] is None
    assert all(p['tunnels'] is None for p in runs['CAVER']['profiles'])
