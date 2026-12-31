"""Bind the five synthetic shells to their sources before reading DFND."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import shell_panel as panel


@pytest.mark.parametrize(
    ('case', 'atoms', 'nominal'),
    [
        ('hollow_sphere_void', 103, 1.4),
        ('hollow_sphere_pocket', 96, 1.4),
        ('hollow_sphere_leaky', 89, 1.8),
        ('pathological_undersampled_sphere', 59, 1.4),
        ('two_openings_open', 89, 1.4),
    ],
)
def test_source_binds_the_ordered_sites_probe_and_numerical_contract(
    case, atoms, nominal
):
    model = panel.source(case)
    assert len(model.atoms) == atoms
    assert model.probe == F(0)
    assert [a.source_id for a in model.atoms] == list(range(atoms))
    assert model.interpretation == 'received_binary64_nm'
    assert panel.PROBES[case][-1] == nominal


def test_foreign_model_and_changed_inputs_fail_before_comparison(tmp_path):
    with pytest.raises(ValueError, match='case'):
        panel.source('two_openings_pinhole')
    case = 'hollow_sphere_void'
    (tmp_path / f'{case}.pdb').write_text('changed')
    with pytest.raises(ValueError, match='digest'):
        panel.source(case, tmp_path)


def test_two_caps_include_both_sides_of_each_closure():
    from devtools.benchlab.shell_replay import read

    row = read('two_openings_open')
    assert [len(cut['openings']) for cut in row['cuts']] == [2, 2, 1, 1, 0, 0]
    assert [cut['probe_A'] for cut in row['cuts'][1:3]] == row['last_changes'][-2][0]
