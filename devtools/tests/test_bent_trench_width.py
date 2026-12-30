from fractions import Fraction as F

from devtools.benchlab import bent_trench_width as trench


def test_independent_geometry_requires_detour_and_supports_two_local_shapes():
    evidence = trench.reference(trench.fixture())
    assert evidence['paths'] == {'elbow': True, 'chord': False}
    narrow, wide = evidence['strips'].values()
    assert F(narrow['width_nm'][1]) < F(narrow['depth_nm'][0])
    assert F(wide['width_nm'][0]) > F(wide['depth_nm'][1])
    assert [row['shape'] for row in (narrow, wide)] == [
        'cleft_candidate',
        'groove_candidate',
    ]
    assert all(F(row['length_nm']) > F(row['width_nm'][1]) for row in (narrow, wide))
