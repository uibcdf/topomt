from fractions import Fraction as F

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.lateral_reference import CASE
from devtools.benchlab.trench_irregular_transfer import candidate_planes, transform
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.geometry import _squared


def test_oblique_scale_is_exact_and_preserves_the_neck_covector():
    a = point((F(1, 4), F(1, 2), F(-1, 4)))
    b = point((F(1, 4), F(3, 4), F(-3, 8)))
    assert _squared(transform(a), transform(b)) == F(25, 16) * _squared(a, b)
    x, y, _ = transform(a)
    assert -4 * x + 3 * y == F(25, 8)
    assert all(F(float(v)) == v for v in transform(b))


def test_projection_gap_recovers_oriented_oblique_layer():
    normal = point((-4, 3, 0))
    # A single positive orientation points from the open witnesses to the recess.
    centers = [transform(point((0, q, 0))) for q in (0, F(1, 2), 1)]
    open_side = [transform(point((1, F(1, 4), 0)))]
    distal = [transform(point((-1, F(3, 4), 0)))]
    assert candidate_planes(centers, open_side, distal, [normal]) == [
        (normal, F(25, 8))
    ]


def test_each_inferred_bent_end_can_be_cut_without_isolating_a_recess():
    data = _read(
        CASE / 'irregular_transfer_bent_v1.json.gz',
        'd0e2c824fe3ade37d106c08637e89b49ad62072442bd5b2b37535faa902440e2',
    )
    assert data['shapes'] == ['cleft_candidate', 'groove_candidate']
    assert len({tuple(row['normal']) for row in data['ends']}) == 2
    for row in data['ends']:
        assert row['status'] == 'separating'
        assert row['opening_groups'] == [[data['opening']], [data['opening']]]
        assert row['direct_to_roof'] == row['locate_original_mouth'] == [True, True]


def test_irregular_recess_recovery_matches_the_oblique_reference_plane_and_bounds():
    data = _read(
        CASE / 'irregular_transfer_oblique_v1.json.gz',
        '24835595d69bd60682653d2dff523cc9b03125c65c609472511b75333056ac7e',
    )
    assert data['status'] == 'measured'
    assert (
        data['reference_plane_matches']
        and data['reference_volumes_include_measurements']
    )
    assert data['selected']['normal'] == ['-4', '3', '0']
    assert data['selected']['offset_nm'] == '25/8'
    near, closure = data['samples']
    assert not near['enclosed_ids']
    assert F(closure['probe_nm']) == F(5, 32)
    assert len(closure['enclosed_ids']) == len(closure['open_ids']) == 1
    assert 0 < F(data['enclosed_nm3'][0]) < F(data['base_nm3'][0])
