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
