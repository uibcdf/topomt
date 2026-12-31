"""Keep factorial comparisons tied to TopoMT's own molecular captures."""

import json
from copy import deepcopy

import pytest

from devtools.benchlab import truxy_factor_review as review


def test_cost_review_matches_all_arms_and_preserves_entry_identity():
    receipt = json.loads(review.RECORD.read_text())
    review.check(receipt)
    assert len(receipt['profiles']) == 7
    assert len(receipt['runs']) == 32
    assert all(len(v['normalized']) == 14 for v in receipt['profiles'].values())
    medians = review.summarize(receipt)
    assert set(medians) == {'13', '13+19', '13+16', '13+16+19'}
    assert medians['13+19']['wall'] < medians['13']['wall']
    assert medians['13+16']['wall'] > medians['13']['wall']


@pytest.mark.parametrize('changed', ['order', 'keys', 'mode', 'coverage', 'path'])
def test_incomplete_or_wrong_route_is_not_an_accepted_replay(changed):
    receipt = deepcopy(json.loads(review.RECORD.read_text()))
    row = receipt['profiles']['5cna/0.14']
    if changed == 'order':
        row['dry'][1] = '0' * 64
    elif changed == 'keys':
        row['array_key'] = 'result-' + '0' * 64
    elif changed == 'mode':
        receipt['runs'][0]['arm'] = '13+16+19'
    elif changed == 'coverage':
        receipt['runs'].pop()
    else:
        receipt['runs'][0]['profile'] = '2pk4/0.15'
    with pytest.raises(ValueError):
        review.check(receipt)


def test_replay_refuses_a_different_binary_before_any_loading(tmp_path):
    from devtools.benchlab.truxy_factor_replay import stage

    source = tmp_path / 'unverified.so'
    source.write_bytes(b'unknown')
    output = tmp_path / 'isolated.so'
    with pytest.raises(ValueError, match='digest'):
        stage(source, output, review.BRIDGE)
    assert not output.exists()


def test_current_replay_keeps_the_two_options_independent():
    from devtools.benchlab.truxy_factor_replay import LIVE, check_run

    rows = json.loads(LIVE.read_text())
    assert {(x['case'], x['arm']) for x in rows} == {
        (name, arm) for name in review.RADII for arm in ('13', '13+19', '13+16')
    }
    for row in rows:
        check_run(row)
        with pytest.raises(ValueError):
            check_run(dict(row, full='different'))
        with pytest.raises(ValueError):
            check_run(dict(row, context_after='different'))
