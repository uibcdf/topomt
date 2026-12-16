"""Recover axial enclosure without giving the estimator the construction axis."""

import pytest

from devtools.benchlab import route_enclosure_study as study


@pytest.mark.parametrize('name,exits', [('two_gaps', 4), ('obstructed_rays', 3)])
def test_independent_additional_controls(name, exits):
    row = study.control_reference(name)
    assert row['regions'] == 1 and row['openings'] == exits
    assert row['locations']['entry']['opening'] != row['locations']['exit']['opening']
    if name == 'two_gaps':
        assert len({p['opening'] for p in row['locations'].values()}) == 4
    else:
        assert row['normal_clear'] == [False] * 4
        assert row['diagonal_clear'] == [True] * 4
