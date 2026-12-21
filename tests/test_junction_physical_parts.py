from fractions import Fraction as F

from devtools.benchlab import junction_physical_parts as study
from devtools.reference_validator.verify._interval import _exact


def test_whole_region_cannot_represent_the_complete_physical_split():
    weights = {1: _exact(F(1)), 2: _exact(F(1))}
    parts = {
        'arm': {1: _exact(F(3, 4)), 2: _exact(F(1))},
        'junction': {1: _exact(F(1, 4)), 2: _exact(0)},
    }
    scores = study.assignment_errors(weights, parts, {1: 'junction', 2: 'arm'})
    assert list(map(F, scores['minimum_whole_region_error_nm3'])) == [F(1, 4)] * 2
    assert list(map(F, scores['misplaced_nm3'])) == [F(3, 4)] * 2
    assert scores['mixed_region_ids'] == [1]


def test_registered_physical_roles_preserve_two_forks_and_one_crossing():
    data = study._read(
        study.lattice.CASE / 'physical_parts_v1.json.gz',
        '031aaf2f1b15e0fcacc51dead84594e1277122436ff8ac0fd34c3f3874868f63',
    )['cases']
    paired = data['paired_channel_junctions']
    crossing = data['four_arm_crossing']
    assert len(paired['roles']) == 7 and 'connector' in paired['roles']
    assert len(crossing['roles']) == 5 and 'connector' not in crossing['roles']
    assert paired['rejected']['width_4'] == {'degrees': [4], 'corridor_count': 0}
    assert paired['alternatives']['width_2']['mixed_region_ids']
    assert data['branched_tube_y']['caps'] == {str(i): [[i]] for i in (1, 2, 3)}
