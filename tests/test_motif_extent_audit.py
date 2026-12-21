"""Preserve uncertain motif extent across admissible assignments."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import motif_extent_audit as study
from devtools.reference_validator.verify._interval import _exact
from topomt.dfnd import available_dfnd_backends


def test_consensus_distinguishes_conflict_from_absent_assignment():
    row = study.consensus(
        {1: _exact(1), 2: _exact(2), 3: _exact(3)},
        [{'1': 'left', '2': 'right'}, {'1': 'left', '2': 'left'}],
    )
    assert row['certain']['left']['regions'] == ['1']
    assert row['unassigned']['regions'] == ['3']
    assert row['disputed'][0]['regions'] == ['2']


def test_tube_disputed_support_and_terminal_incidence():
    rows = study.tube()
    narrow = rows['narrow_interval']['20']
    assert narrow['start']['disputed'][0]['regions']
    assert narrow['lower']['disputed'][0]['regions']
    assert not narrow['upper']['disputed']
    assert F(narrow['start']['disputed'][0]['volume_nm3'][0]) > 0


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_adjacent_forks_keep_a_disputed_corridor(backend):
    result = study.junction('paired_channel_junctions', backend=backend)
    assert 'ascending_ties' in result['accepted']
    assert 'descending_ties' in result['accepted']
    assert 'width_4' in result['rejected']
    assert any('connector' in r['roles'] for r in result['agreement']['disputed'])
