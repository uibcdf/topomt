"""Replay the bounded search and its independent checks."""

import gzip
import json
from hashlib import sha256

import pytest

from devtools.benchlab import closure_refinement_study as study


@pytest.fixture(scope='module')
def replay():
    return study.run()


@pytest.mark.parametrize(
    'name,status,upper,inside',
    [
        ('throat_first', 'preserved', (2, 2), (2, 2)),
        ('mouth_first', 'preserved', (1, 1), (1, 1)),
        ('simultaneous', 'exhausted', (2, 1), None),
        ('narrow_interval', 'throat_first', (2, 2), (2, 2)),
        ('reverse', 'mouth_first', (1, 1), (1, 1)),
        ('substep', 'exhausted', (2, 1), (2, 2)),
    ],
)
def test_both_orders_and_unresolved_near_coincidence(
    replay, name, status, upper, inside
):
    case = replay['cases'][name]
    first, result = case['initial'], case['refined']
    assert len(first['samples']) == 20
    assert result['status'] == status
    extra = result['samples']
    assert len(extra) <= 8 and bool(extra) == (status != 'preserved')
    if status == 'exhausted':
        assert len(extra) == 8
    lo, hi = first['bounds']
    for s in extra:
        assert s['probe_nm'] == lo + (hi - lo) / 2
        if s['status'] == 'joined':
            lo = s['probe_nm']
        else:
            hi = s['probe_nm']
    assert result['bounds'] == [lo, hi]
    checks = case['checks']
    for key, counts in [('lower', (1, 2)), ('upper', upper), ('inside', inside)]:
        if counts is None:
            assert key not in checks
            continue
        proof = checks[key]['proof']
        assert (proof['regions'], proof['openings']) == counts
        if key == 'inside':
            assert checks[key]['probe_nm'] not in {
                s['probe_nm'] for s in extra + first['samples']
            }
    if upper == (2, 2):
        assert (result['selected'] or first['selected']) == hi
        assert case['scores'] == dict(correct=list(range(18)), wrong=[], undecided=[])
        assert case['cut']['crossings'] == [[4, 6, 1], [5, 8, 1]]
        assert not case['cut']['incident_on_losses']
    else:
        assert result['selected'] is None and first['selected'] is None
        assert 'cut' not in case


def test_archived_refinement(replay):
    raw = (study.CASE / 'closure_refinement_results_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        '24ba40289c8bd73b369b0671fa42f00ae50d793a563f773475a1706b8d6c3c46'
    )
    saved = json.loads(gzip.decompress(raw))
    actual = json.loads(json.dumps(replay))
    for data in (saved, actual):
        for row in data['cases'].values():
            refs = row.pop('scientific_attribution')['references']
            assert any(r['context']['method'] == 'dfnd' for r in refs)
    assert saved == actual
