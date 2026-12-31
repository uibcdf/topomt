"""Check the molecular handoff without downloading or analyzing 3PGF in CI."""

import json
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from devtools.benchlab import paired_pdb_access as paired


def test_input_identity_checked_before_conversion(tmp_path):
    path = tmp_path / '3PGF.cif'
    path.write_text('changed source')
    with pytest.raises(ValueError, match='3PGF'):
        paired.prepare(path)


def test_anchor_uses_both_end_and_half_line_with_strict_contact():
    # A point behind the start must use the endpoint. An obstacle in front
    # can intersect the ray even when the center itself is free.
    origin = [0, 0, 0]
    ray = [2, 0, 0]
    assert paired.clear_ray(origin, ray, [[-2, 0, 0]], [1], 0.5)
    assert not paired.clear_ray(origin, ray, [[-1.5, 0, 0]], [1], 0.5)
    assert not paired.clear_ray(origin, ray, [[2, 1.5, 0]], [1], 0.5)
    assert not paired.clear_ray(origin, ray, [[2, 0, 0]], [1], 0.5)
    assert paired.clear_ray(origin, ray, [[2, 1.501, 0]], [1], 0.5)
    with pytest.raises(ValueError):
        paired.clear_ray(origin, [0, 0, 0], [[1, 0, 0]], [1], 0.5)


def test_wall_reads_once_per_feature_and_checks_ownership():
    calls = []

    def read(fid):
        calls.append(fid)
        return dict(component_key='left', wall_atom_indices=[4, 6])

    topo = SimpleNamespace(get_feature_atom_contacts=read)
    row = dict(feature_id='POC-1', component_key='left')
    assert paired.wall_indices(topo, [row, row]) == {'POC-1': [4, 6]}
    assert calls == ['POC-1']
    with pytest.raises(ValueError, match='owner'):
        paired.wall_indices(topo, [row, dict(row, component_key='right')])


def test_deposited_3pgf_both_anchors_reach_a_common_opening_per_capture():
    directory = Path(__file__).resolve().parents[2] / 'devguide/evidence'
    expected_patches = {
        ('R', 1.0): 173,
        ('R', 1.4): 167,
        ('RF', 1.0): 210,
        ('RF', 1.4): 191,
    }
    mapping = None
    intervals = {}
    for (view, probe), count in expected_patches.items():
        path = directory / f'paired_3pgf_v1/{view}{probe}.jsonl'
        prep, capture, first, second = map(json.loads, path.read_text().splitlines())
        assert [row['stage'] for row in (prep, capture, first, second)] == [
            'prepared',
            'capture',
            'point',
            'point',
        ]
        assert prep['source_sha256'] == paired.SOURCE
        assert (prep['view'], prep['probe_A'], prep['dry']) == (view, probe, 'face')
        assert prep['atoms'] == (2777 if view == 'R' else 6075)
        assert (
            prep['indices_sha256']
            == sha256(np.arange(prep['atoms'], dtype='<i8').tobytes()).hexdigest()
        )
        if mapping is None:
            mapping = prep['mapping']
        assert len(set(mapping)) == 63 and prep['mapping'] == mapping
        for key in ('result_key', 'component_key', 'feature_id', 'openings'):
            assert first[key] and first[key] == second[key]
        for i, sample in enumerate([first, second], 1):
            assert sample['ring'] == str(i)
            assert (
                sample['fit'],
                sample['access'],
                sample['hull'],
                sample['ray_clear'],
            ) == ('free', 'open', 'interior', True)
            position = sample['center_nm'], sample['fit_interval_nm']
            assert position == intervals.setdefault(i, position)
            assert sample['fit_interval_nm'][0] > probe / 10
        (mouth,) = first['openings'].values()
        assert mouth['mouth_id'] and len(set(mouth['patch_ids'])) == count
        assert mouth['region_ids']
        assert set(mouth['atom_indices']).isdisjoint(mapping)
        assert (
            0
            <= min(mouth['atom_indices'])
            <= max(mouth['atom_indices'])
            < prep['atoms']
        )
