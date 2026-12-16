"""Transverse escape may differ between arms of the same U-shaped passage."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import u_section_reference as ref


@pytest.mark.parametrize('name, count', [('original', 104), ('window', 100)])
def test_independent_u_geometry(name, count):
    source = ref.model(name)
    assert len(source.atoms) == count
    assert len(ref.path(source)) == 6
    cases = ref.targets(name, source)
    assert cases['bridge']['reachable'] == {'middle': []}
    assert cases['left_bevel']['present'] == ['right']
    assert cases['right_bevel']['present'] == ['left']
    for side in ('left', 'right'):
        assert cases[f'{side}_bevel']['reachable'] == {side: []}
    assert cases['z6']['together'] and not cases['z7.5']['together']
    if name == 'original':
        assert len(cases) == 7 and not cases['z6']['present']
        return
    assert len(cases) == 13
    assert cases['z6']['reachable'] == {'left': ['side'], 'right': ['side']}
    assert cases['z7.5']['reachable'] == {'left': [], 'right': ['side']}
    assert cases['onset_below']['present'] == []
    assert cases['onset_above']['reachable']['left'] == ['side']
    assert cases['split_below']['together']
    assert not cases['split_above']['together']
    assert cases['end_below']['present'] == ['side']
    assert cases['end_above']['present'] == []
    lower, upper = map(F, ref.thresholds(source)['shared_nm'])
    assert F('0.0165') < lower <= upper < F('0.0167')
