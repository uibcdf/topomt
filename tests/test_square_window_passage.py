"""Check fixed apertures, gap geometry and independent opening membership."""

import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import square_window_reference as ref


@pytest.fixture(scope='module')
def checked():
    raw = (ref.CASE / 'reference_v1.json').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '5f8fcb6591bddea491334c0073cbf70237b20df880e37514e50a75b309b75711'
    )
    replay = ref.survey()
    assert replay == json.loads(raw)
    return replay['profiles']


def test_layer_additions_preserve_both_caps_and_source_ids():
    previous: dict[int, tuple[F, F, F]] = {}
    for k in range(8):
        model = ref.model(f'extension_{k}')
        atoms = {a.source_id: a.center for a in model.atoms}
        assert previous.items() <= atoms.items()
        assert set(atoms) == set(range(4 * (k + 1))) | set(range(32, 36))
        assert len({v[2] for v in atoms.values()}) == k + 2
        assert {a.radius for a in model.atoms} == {F(0.188)}
        assert model.probe == F(0.04)
        previous = atoms
    with pytest.raises(ValueError, match='variant'):
        ref.model('extension_8')


def test_single_gap_formula_rejects_two_separate_gaps():
    source = ref.model('extension_7')
    atoms = tuple(a for a in source.atoms if a.source_id // 4 not in (2, 6))
    box = ref.Box(atoms[0].center, atoms[-1].center)
    with pytest.raises(ValueError, match='only one extended gap'):
        ref.profile(replace(source, atoms=atoms, domain=box).with_center_hull())


def test_central_gap_changes_the_position_of_confinement(checked):
    left = checked['extension_4']['profile']
    middle = checked['central_gap']['profile']
    assert left['closed_nm'] == middle['closed_nm']
    assert left['entry_nm'] != middle['entry_nm']
    assert middle['entry_nm'] == middle['exit_nm']
    assert not left['midpoint_lateral_exit']
    assert middle['midpoint_lateral_exit']


@pytest.mark.parametrize('k', range(8))
def test_forward_length_and_hull_opening_inventory(k, checked):
    case = f'extension_{k}'
    row = checked[case]
    shape = row['profile']
    expected = 3 if k < 6 else (6 if k == 6 else 2)
    assert shape['predicted_openings'] == row['physical']['openings'] == expected
    assert row['physical']['regions'] == 1
    lo, hi = map(F, shape['entry_nm'])
    assert hi - lo < F('1e-11')
    if k == 7:
        assert lo == hi == F('1.5')
    else:
        h2 = (F(0.188) + F(0.04)) ** 2 - F(0.175) ** 2
        assert (lo - k * F(3, 16)) ** 2 <= h2 <= (hi - k * F(3, 16)) ** 2
    assert shape['midpoint_lateral_exit'] == (k < 4)
    assert set(row['physical']['locations']) == {
        'entry',
        'exit',
        'x-',
        'x+',
        'y-',
        'y+',
    }
