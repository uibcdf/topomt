"""Pin the full all-site results separately from the lightweight controls."""

from collections import Counter
from fractions import Fraction as F

import pytest

from devtools.benchlab.layer_positions import check_cage
from devtools.benchlab.layer_replay import PROBES, SCHEMA, read, replay, source
from devtools.reference_validator.model import record_digest

PANEL = {
    'onion_shells_3': (
        [(8, 0)],
        'e58e5ca40c9b779a4dd337afeed1326479d4016a7c44631407f3bbc897fd5d96',
    ),
    'pathological_star_void': (
        [(4, 0)],
        '5cb18651fc585c97c3469084b27dd1296f77b37d3baafd09facd8af88d0498ae',
    ),
    'two_chambers_septum': (
        [(2, 0)],
        'a3b0ece5320a9714c949cf3d31a08702f55d638a6766bd549a4be679f58d44fd',
    ),
    'swiss_cheese_sparse': (
        [(3, 10)],
        'f49b569022244d53e346bb51cf1a68f2a56477a789f5f258c95611e699a32c28',
    ),
    'packed_blob_dense': (
        [(1, 0), (0, 0)],
        'bf6b6c430729d9216d3850381545210098ede8b5b7a42dc05a7749cef12bad9e',
    ),
    'pathological_packed_blob_loose': (
        [(31, 29), (4, 2)],
        '979c487e33e397a2e1baed4ac82ce20c01fb251a8c45f52be8ea52e0f434d045',
    ),
}


@pytest.mark.parametrize('case', PANEL)
def test_independent_counts_and_each_registered_owner(case):
    record = read(case)
    counts, digest = PANEL[case]
    assert record['schema'] == SCHEMA and record_digest(record) == digest
    model = source(case)
    for cut, obs, probe, (regions, exits) in zip(
        record['cuts'], record['observed'], PROBES[case], counts, strict=True
    ):
        assert probe == cut['probe_A'] == obs['probe_A']
        assert cut['cells'] == len(model.atoms)
        assert obs['regions'] == regions == len(cut['regions']) == len(obs['parents'])
        assert (
            obs['openings'] == exits == sum(len(r['openings']) for r in cut['regions'])
        )
        assert obs['dry']['cells'] and obs['dry']['edges']
        assert obs['public_families'].get('mouth', 0) == exits
        assert len({p['feature_id'] for p in obs['parents']}) == regions
        assert len({k for p in obs['parents'] for k in p['mouth_ids']}) == exits
        assert sorted(k for p in obs['parents'] for k in p['opening_ids']) == list(
            range(1, exits + 1)
        )
        for region, parent in zip(cut['regions'], obs['parents'], strict=True):
            n = len(region['openings'])
            assert n == len(parent['mouth_ids'])
            assert parent['feature_type'] == {0: 'void', 1: 'pocket'}.get(n, 'channel')
            assert region['capacity_A'][1] > probe
            if not n and len(region['wall_sites']) == 4:
                assert probe == 1.4
                check_cage(model, region['wall_sites'], region['witness_nm'])


def test_two_closed_sheets_separate_the_bands_and_the_core_needs_more_wall_atoms():
    r = read('onion_shells_3')
    cut = r['cuts'][0]
    assert Counter(g['band'] for g in cut['regions']) == {0: 1, 1: 4, 2: 3}
    assert [s['faces'] for s in cut['separators']] == [70, 292]
    assert all(F(s['cover_squared_nm2']) < F('0.328') ** 2 for s in cut['separators'])
    i = cut['landmarks'][0]['region']
    assert len(cut['regions'][i]['wall_sites']) == 37
    assert len(r['observed'][0]['parents'][i]['support']) == 11


def test_loose_packing_splits_a_channel_into_a_pocket_and_a_void():
    row = read('pathological_packed_blob_loose')
    first, last = row['observed']
    links = row['cuts'][0]['next_owners']
    pairs = [
        (first['parents'][i]['feature_id'], p['feature_id'])
        for i, p in zip(links, last['parents'], strict=True)
    ]
    assert sorted(pairs) == [
        ('CHA-1', 'POC-2'),
        ('CHA-1', 'VOI-2'),
        ('CHA-2', 'VOI-1'),
        ('POC-1', 'POC-1'),
    ]


def test_dense_tiny_void_and_its_loss_on_a_live_query():
    row = read('packed_blob_dense')
    assert row['cuts'][0]['regions'][0]['capacity_A'] == [1.401859, 1.40186]
    assert row['cuts'][1]['regions'] == []
    assert replay(row) == row['observed']
