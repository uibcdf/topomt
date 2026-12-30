from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import slotted_trench_reference as ref
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.trench_ends import end_geometry, recess_comparison


@pytest.mark.parametrize(
    ('case', 'shape', 'max_gap'),
    (
        ('shallow', 'groove_candidate', F(1, 8)),
        ('deep', 'cleft_candidate', F(1, 8)),
        ('boundary', 'unresolved', F(9, 64)),
    ),
)
def test_exact_end_witness_and_cap_closure_share_the_same_limit(case, shape, max_gap):
    result = end_geometry(case, ref.fixture(case, ref.PROBES[0]))
    assert result['shape'] == shape
    assert F(result['original_half_nm']) == F(7, 16)
    assert F(result['extended_half_nm']) == F(17, 32)
    assert F(result['cap_cut_nm']) == F(37, 64)
    assert F(result['terminal_limit_squared_nm2']) == F(11, 64) ** 2 + F(1, 8) ** 2 + (
        max_gap**2
    )
    assert len(result['routes']) == 2


def test_missing_end_wall_atom_invalidates_the_cap_proof():
    model = ref.fixture('shallow', ref.PROBES[0])
    atoms = tuple(a for a in model.atoms if a.center != (F(3, 4), F(0), F(1, 4)))
    with pytest.raises(ValueError, match='missing site'):
        end_geometry('shallow', replace(model, atoms=atoms))


def test_recess_controls_retain_distal_volume_at_neck_closure():
    rows = recess_comparison()
    assert len(rows['lateral']['interiors']) == 1
    paired = list(rows['paired']['interiors'].values())
    assert len(paired) == 2
    assert paired[0]['volume_nm3'] == paired[1]['volume_nm3']
    assert paired[0]['feature_id'] != paired[1]['feature_id']
    assert F(paired[0]['volume_nm3'][0]) > 0


@pytest.mark.parametrize(
    ('case', 'digest'),
    (
        ('shallow', 'd34d8b1e81553300b8f0533b56b276c416bfba42b5c24c150a878dac21f9c880'),
        ('deep', '910a04514810d4913b1bbac014cee09cc1a1b3b5d3d925b6f9a3b3428c210a84'),
        (
            'boundary',
            'ed9d5084059684b789f063b7692c0e3fb4fcf66329c0777816e783de86bd109d',
        ),
    ),
)
def test_public_capture_keeps_the_opening_but_the_distal_bands_have_none(case, digest):
    data = _read(ref.CASE / f'trench_ends_{case}_v1.json.gz', digest)
    partition = data['partition']
    assert F(19, 20) < F(partition['inside_fraction'][0]) < F(24, 25)
    left, band, core, other_band, right = partition['band_opening_ids']
    assert left == right == []
    assert core == band == other_band == [1]
    assert len(data['observations']) == 4
    for row in data['observations']:
        assert row == dict(access='open', fit='free', owner='POC-1', openings=[1])
