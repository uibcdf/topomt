import gzip
import json

import pytest

from devtools.benchlab.molecular_probe_sites import sample_indices
from devtools.benchlab.provider_molecular_panel import EXPANDED_CASES, MOLECULAR


def test_site_sampling_is_even_and_preserves_original_indices():
    assert sample_indices(0) == ()
    assert sample_indices(1) == (0,)
    assert sample_indices(2) == (0, 1)
    assert sample_indices(5) == (0, 2, 4)
    assert sample_indices(8) == (0, 3, 7)


@pytest.mark.parametrize('case', EXPANDED_CASES)
def test_expanded_receipts_bind_site_evidence_to_the_same_receptor(case):
    receipt_path = MOLECULAR / case / 'provider_panel_v2.json.gz'
    receipt = json.loads(gzip.decompress(receipt_path.read_bytes()))
    assert receipt['case'] == case
    assert receipt['schema'] == 'topomt.benchlab.molecular-providers/2'
    assert {
        key: (val['version'], val['site_kind'])
        for key, val in receipt['probe_site_providers'].items()
    } == {
        'pocketeer': ('0.4.0', 'alpha_spheres'),
        'alphaspace2': ('0.1.2', 'beta_sites'),
    }
    features = {record['feature_id'] for record in receipt['dfnd']}
    for provider in receipt['probe_site_providers'].values():
        assert (
            provider['submitted_atom_records_sha256']
            == receipt['fpocket']['submitted_atom_records_sha256']
        )
        for row in provider['rows']:
            assert tuple(
                s['site_index'] for s in row['sampled_sites']
            ) == sample_indices(row['site_count'])
            for site in row['sampled_sites']:
                if site['feature_id'] is not None:
                    assert site['feature_id'] in features
                    assert site['fit'] == 'free'
                if 'all_atom_check' in site:
                    assert site['all_atom_check']['fit'] == site['fit']


def test_2pk4_pocketeer_response_changes_with_the_selected_receptor():
    folder = MOLECULAR / '2pk4'
    full = json.loads(
        gzip.decompress((folder / 'provider_panel_v2.json.gz').read_bytes())
    )
    protein = json.loads(
        gzip.decompress((folder / 'provider_protein_control_v2.json.gz').read_bytes())
    )
    prior = json.loads((folder / 'static_panel_v1.json').read_bytes())
    assert full['pdb_sha256'] == protein['pdb_sha256']
    assert (
        protein['input_arrays_sha256']
        == prior['ligand']['cuts'][-1]['input_arrays_sha256']
    )
    assert not full['probe_site_providers']['pocketeer']['rows']
    pockets = protein['probe_site_providers']['pocketeer']['rows']
    assert len(pockets) == 3
    assert all(any(s['feature_id'] for s in row['sampled_sites']) for row in pockets)
