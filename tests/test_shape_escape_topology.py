"""Keep every open route and attached mouth when reducing the validation domain."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import shape_escape_reference as ref
from devtools.benchlab import shape_escape_topology as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.reference_validator.model import Box


def test_the_smaller_domain_requires_complete_walls_and_a_large_enough_probe():
    model = ref.controls.fixture('stepped_floor')[0]
    assert len(model.atoms) > 256
    for probe in (ref.BASE, ref.TEST):
        reduced = study.reduce_model(model, probe)
        assert len(reduced.atoms) <= 256
        assert isinstance(model.domain, Box) and isinstance(reduced.domain, Box)
        assert reduced.domain.upper[2] == model.domain.upper[2]
        assert set(reduced.atoms) < set(model.atoms)
    with pytest.raises(ValueError, match='radius'):
        study.reduce_model(model, F(0))
    with pytest.raises(ValueError, match='bank'):
        study.reduce_model(replace(model, atoms=model.atoms[1:]), ref.TEST)
    for site in ((6, 0, 4), (0, 0, 1)):
        missing = tuple(v * ref.P for v in site)
        incomplete = tuple(a for a in model.atoms if a.center != missing)
        assert len(incomplete) == len(model.atoms) - 1
        with pytest.raises(ValueError, match='sheet'):
            study.reduce_model(replace(model, atoms=incomplete), ref.TEST)


def test_the_intermediate_probe_splits_the_eight_mouths_across_four_parents():
    result = study.check_case('stepped_floor', radii=(F(0.439),))
    (profile,) = result['cuts']
    assert profile['regions'] == 4
    assert profile['openings'] == 8
    assert sorted(len(row['mouths']) for row in profile['assignment'].values()) == [
        1,
        1,
        1,
        5,
    ]


@pytest.mark.parametrize('replacement', [('POC-2', 'MOU-1'), ('POC-1', 'MOU-2')])
def test_repeated_witnesses_must_agree_on_both_parent_and_opening(replacement):
    class RepeatedPatch:
        def query_anchors(self, *, anchors, pairs):
            return {
                'locations': {
                    k: dict(region_id='R', boundary_patch_id='P') for k in anchors
                }
            }

    rows = [(str(i), (i, 0, 0), 'POC-1', 'MOU-1') for i in range(32)]
    rows.append(('last', (32, 0, 0), *replacement))
    with pytest.raises(ArithmeticError, match='Contradictory membership at last'):
        study._assign(RepeatedPatch(), rows)


@pytest.mark.parametrize(
    'case, digest, groups',
    [
        (
            'stepped_floor',
            '60b52173fd947c5f32480d8e391dce12781896866e21325619c83a15038a560e',
            [[1], [1], [1, 1, 1, 5], [1, 1, 1, 1, 4], [0] * 7, [0] * 7, []],
        ),
        (
            'transition',
            '5a2e9a051d91ddd637c22b094fc1791a6b28d6e2da20ed2fd5d2e63c5338ca64',
            [[1], [1], [8], [8], [0] * 8, [0] * 8, []],
        ),
    ],
)
def test_complete_independent_assignments_follow_each_capture(case, digest, groups):
    result = _read(ref.ROOT / f'shape_escape_topology_{case}_v1.json.gz', digest)
    model = ref.controls.fixture(case)[0]
    assert result['source_atoms'] == len(model.atoms)
    assert result['replay_sha256'] == study.replay.REPLAYS[case]
    for cut, probe, expected in zip(
        result['cuts'], study.replay.RADII, groups, strict=True
    ):
        assert F(cut['probe_nm']) == probe
        reduced = study.reduce_model(model, probe)
        assert cut['reduced_model_sha256'] == reduced.digest
        assert cut['validator_atoms'] == len(reduced.atoms)
        mapped = list(cut['assignment'].values())
        assert sorted(len(row['mouths']) for row in mapped) == expected
        assert (
            len({row['feature_id'] for row in mapped})
            == cut['regions']
            == len(expected)
        )
        assert (
            len({m for row in mapped for m in row['mouths'].values()})
            == cut['openings']
            == sum(expected)
        )
