"""Larger-workload evidence keeps matched inputs, precise bounds and real workers."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path
from zipfile import ZipFile

from devtools.reference_validator.model import decode_scalar
from devtools.reference_validator.volume_request import VolumeRequest

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / 'devguide/evidence/reference_validator_larger_systems_v1'


def test_larger_fixtures_preserve_all_atoms_and_exact_pdb_mapping():
    with ZipFile(BASE / 'receiving.zip') as saved:
        for name, count in [('blind_well_d8_r6', 172), ('blind_well_d12_r6', 209)]:
            folder = (
                f'devguide/evidence/reference_validator_larger_systems_v1/cases/{name}'
            )
            raw = json.loads(saved.read(folder + '/model.json'))
            # Inspect the immutable numerical record; full hull admission is
            # already executed in each retained independent fresh reader.
            assert len(raw['atoms']) == count > 94
            assert [a['source_id'] for a in raw['atoms']] == list(range(count))
            inp = json.loads(saved.read(folder + '/input.json'))
            pdb = saved.read(inp['source_pdb'])
            assert hashlib.sha256(pdb).hexdigest() == inp['pdb_sha256']
            records = [
                r
                for r in pdb.decode().splitlines()
                if r.startswith(('ATOM  ', 'HETATM'))
            ]
            assert len(records) == count
            assert [int(r[6:11]) for r in records] == inp['pdb_atom_serials']
            for row, atom in zip(records, raw['atoms']):
                assert [decode_scalar(v) for v in atom['center']] == [
                    Fraction(row[a:b].strip()) / 10
                    for a, b in [(30, 38), (38, 46), (46, 54)]
                ]
                assert decode_scalar(atom['radius']) == Fraction(47, 250)
            assert decode_scalar(raw['probe']) == Fraction(7, 50)
            assert raw['domain']['kind'] == 'center_hull'


def test_every_larger_configuration_has_identical_mathematics_and_requests():
    plan = json.loads((BASE / 'plan.json').read_text())
    manifest = json.loads((BASE / 'capsule_manifest.json').read_text())
    assert len(plan['jobs']) == 18 and len(plan['reads']) == 2
    assert (
        hashlib.sha256((BASE / 'receiving.zip').read_bytes()).hexdigest()
        == manifest['archive_sha256']
    )

    def science(record):
        return {
            k: x
            for k, x in record.items()
            if k not in {'verifier_files_sha256', 'python_version'}
        }

    with ZipFile(BASE / 'receiving.zip') as saved:
        assert len(saved.namelist()) == len(set(saved.namelist()))
        assert set(saved.namelist()) == set(manifest['members'])
        for n, h in manifest['members'].items():
            assert not n.startswith('/') and '..' not in Path(n).parts
            assert hashlib.sha256(saved.read(n)).hexdigest() == h
        for row in plan['execution_order']:
            spec = json.loads(saved.read(row['protocol']))
            assert (
                hashlib.sha256(saved.read(row['protocol'])).hexdigest() == row['sha256']
            )
            for obj in spec['inputs'].values():
                assert (
                    hashlib.sha256(saved.read(obj['path'])).hexdigest() == obj['sha256']
                )
            prefix = str(Path(row['protocol']).parent / 'receiving')
            result = json.loads(saved.read(prefix + '/verification.json'))
            reference = json.loads(saved.read(spec['inputs']['reference']['path']))
            cert = json.loads(saved.read(spec['inputs']['certificate']['path']))
            assert science(result) == science(reference)
            request = VolumeRequest.from_record(cert['request'])
            assert result['precision_status'] == 'resolved'
            assert result['topology_complete']
            assert request.satisfied(
                decode_scalar(result['volume_lower']),
                decode_scalar(result['volume_upper']),
            )
            assert all(
                request.satisfied(decode_scalar(r['lower']), decode_scalar(r['upper']))
                for r in result['regions']
            )
            if row['stage'] == 'solve':
                assert json.loads(saved.read(prefix + '/certificate.json')) == cert


def test_larger_runs_keep_real_worker_counts_resource_reserves_and_rotated_order():
    plan = json.loads((BASE / 'plan.json').read_text())
    index = json.loads((BASE / 'receiving_index.json').read_text())
    assert index['scientific_benchmark_commands'] == 20
    assert index['default_mode'] == 'serial'
    assert not index['general_scaling_claim'] and not index['zero_impact_guarantee']
    for name in ['blind_well_d8_r6', 'blind_well_d12_r6']:
        rows = [r for r in plan['jobs'] if r['name'] == name]
        assert [r['mode'] for r in rows] == [
            'serial',
            'parallel2',
            'parallel4',
            'parallel2',
            'parallel4',
            'serial',
            'parallel4',
            'serial',
            'parallel2',
        ]
    with ZipFile(BASE / 'receiving.zip') as saved:
        for row in plan['execution_order']:
            p = Path(row['protocol'])
            spec = json.loads(saved.read(p.as_posix()))
            execution = json.loads(saved.read((p.parent / 'execution.json').as_posix()))
            assert execution['exit_code'] == 0 and execution['stop_reason'] is None
            assert execution['group_termination_checked']
            assert len(execution['cpu_affinity']) == spec['cpus'] <= 4
            assert execution['address_space_bytes'] == 2 * 1024**3
            assert execution['cpu_soft_seconds'] == 300
            assert execution['cpu_hard_seconds'] == 330
            assert all(s['host']['safe'] for s in execution['samples'])
    for row in index['entries']:
        expected = {
            'serial': 0,
            'parallel2': 2,
            'parallel4': 4,
            'shared_serial_saved_read': 0,
        }[row['mode']]
        assert row['actual_max_task_workers'] == expected
        assert row['niceness'] >= 10
        if row['sampled_task_niceness_range'] is not None:
            assert min(row['sampled_task_niceness_range']) >= 10
