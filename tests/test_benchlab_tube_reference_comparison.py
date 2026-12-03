"""Guard the two-tube panel's versioned Model matches and interpretation."""

import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import pytest

from devtools.reference_validator.model import decode_scalar, record_digest
from devtools.reference_validator.volume_request import VolumeRequest

BASE = (
    Path(__file__).resolve().parents[1]
    / 'docs/content/benchlab/synthetic/artifacts/tube_reference_comparison_v1'
)


def test_tube_replay_requires_the_recorded_wet_and_dry_graphs():
    from devtools.benchlab.tube_shared_faces import _check_record

    name = 'narrow_1_4'
    wet = json.loads((BASE.parent / 'tube_shared_faces_v1.json').read_text())[
        'profiles'
    ][name]
    dry_file = (
        Path(__file__).resolve().parents[1]
        / 'devguide/DFND/corrections/protein_dry_prefilter_2026_12_02.json'
    )
    dry = json.loads(dry_file.read_text())['synthetic_checks']['tube_profiles'][name]
    row = dict(
        wet,
        **{k: dry[k] for k in ('dry_sha256', 'dry_counts', 'scientific_graph_sha256')},
    )
    _check_record(name, row)
    for field in ('graph_sha256', 'public_ids_sha256', 'dry_sha256'):
        with pytest.raises(ValueError, match=field):
            _check_record(name, dict(row, **{field: 'altered'}))


def test_strict_tube_profiles_match_the_same_certified_models():
    historical = json.loads((BASE / 'summary.json').read_text())
    current = json.loads((BASE.parent / 'tube_shared_faces_v1.json').read_text())
    assert current['reference_archive_sha256'] == historical['archive_sha256']
    assert set(current['profiles']) == {r['id'] for r in historical['profiles']}
    with ZipFile(BASE / 'receiving.zip') as archive:
        for profile in historical['profiles']:
            name = profile['id']
            row = current['profiles'][name]
            model = json.loads(archive.read(f'outputs/{name}/native/model.json'))
            assert row['model_sha256'] == record_digest(model)
            expected = profile['reference_regions'], profile['hull_patches']
            assert (row['regions'], row['openings']) == expected
            reference = row['reference']
            assert (
                reference['reference_regions'],
                reference['reference_openings'],
            ) == expected
            assert row['features'] == (
                {'channel': 1, 'mouth': 2} if row['regions'] else {}
            )
            assert bool(reference['checked_node_witnesses']) == bool(row['regions'])
            assert reference['checked_hull_face_witnesses'] >= row['openings']


def test_comparison_preserves_exact_model_binding_and_volume_requests():
    summary = json.loads((BASE / 'summary.json').read_text())
    archive = BASE / 'receiving.zip'
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == summary['archive_sha256']
    assert summary['execution']['commands'] == 12
    with ZipFile(archive) as saved:
        assert sorted(saved.namelist()) == sorted(summary['members'])
        for name, digest in summary['members'].items():
            assert not Path(name).is_absolute() and '..' not in Path(name).parts
            assert hashlib.sha256(saved.read(name)).hexdigest() == digest

        def read(name):
            return json.loads(saved.read(name))

        expected = {
            'narrow_1_2': (1, 2),
            'narrow_1_4': (1, 2),
            'narrow_2_5': (0, 0),
            'wide_1_4': (1, 2),
            'wide_2_5': (1, 2),
            'wide_5_0': (0, 0),
        }
        assert {row['id'] for row in summary['profiles']} == set(expected)
        for row in summary['profiles']:
            prefix = f'outputs/{row["id"]}'
            old = read(f'inputs/{row["id"]}/model.json')
            model = read(f'{prefix}/native/model.json')
            native = read(f'{prefix}/native/observation.json')
            proof = read(f'{prefix}/reference/certificate.json')
            topology = read(f'{prefix}/reference/topology.json')
            volume = read(f'{prefix}/reference/volume.json')
            comparison = read(f'{prefix}/reference/comparison.json')
            assert [atom['center'] for atom in model['atoms']] == [
                atom['center'] for atom in old['atoms']
            ]
            assert [atom['source_id'] for atom in model['atoms']] == [
                atom['source_id'] for atom in old['atoms']
            ]
            assert model['probe'] == old['probe'] and model['domain'] == old['domain']
            assert (
                record_digest(model) == native['model_sha256'] == proof['model_sha256']
            )
            assert (
                proof['model_sha256']
                == topology['model_sha256']
                == comparison['model_sha256']
            )
            assert len(native['changed_radius_source_ids']) == len(model['atoms'])
            regions, patches = expected[row['id']]
            assert (topology['n_components'], topology['n_boundary_patches']) == (
                regions,
                patches,
            )
            assert (row['reference_regions'], row['hull_patches']) == (regions, patches)
            request = VolumeRequest.from_record(proof['request'])
            assert (
                proof['request']
                == read(f'inputs/{row["id"]}/certificate.json')['request']
            )
            assert volume['precision_status'] == 'resolved'
            lo = decode_scalar(volume['volume_lower'])
            hi = decode_scalar(volume['volume_upper'])
            assert request.satisfied(lo, hi)
            assert all(
                request.satisfied(decode_scalar(r['lower']), decode_scalar(r['upper']))
                for r in volume['regions']
            )
            assert len(volume['regions']) == regions
            if not regions:
                assert lo == hi == 0
                assert row['native_banks'] > 0
                assert row['native_public_types']['Mouth'] > 0
                assert row['carrier_counts'] == {
                    'empty_whole_domain': row['native_banks']
                }
            else:
                assert lo > 0
                assert row['native_public_types']['Channel'] == 1
                passage = comparison['reference_patch_connection']
                assert {
                    value['boundary_patch_id']
                    for value in passage['locations'].values()
                } == {
                    'PATCH-1',
                    'PATCH-2',
                }
                assert len(passage['pairs']) == 1 and passage['pairs'][0]['connected']
                assert (
                    passage['pairs'][0]['path_certificate']['model_sha256']
                    == proof['model_sha256']
                )
