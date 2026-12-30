from fractions import Fraction as F

from devtools.benchlab import slotted_trench_reference as slot
from devtools.benchlab import trench_course_review as review
from devtools.benchlab.asymmetric_chamber import _read
from devtools.reference_validator.model import point


def test_width_on_a_sideways_step_uses_the_banks_and_credits_no_length():
    model = slot.fixture('shallow', slot.PROBES[1])
    roof = model.domain.upper[2]
    start = point((0, 0, roof))
    stop = point((0, F(1, 64), roof))
    width = review.width_bounds(
        model, start, stop, (F(1, 4), F(3, 8)), point((1, 0, 0))
    )
    assert width is not None and F(1, 2) <= width[0] <= width[1] < F(3, 4)
    assert review.forward_length(start, stop, point((1, 0, 0))) == (0, 0)


def test_width_rejects_a_span_that_leaves_the_clear_region():
    model = slot.fixture('shallow', slot.PROBES[1])
    roof = model.domain.upper[2]
    assert (
        review.width_bounds(
            model,
            point((0, 0, roof)),
            point((0, F(1, 2), roof)),
            (F(1, 4), F(3, 8)),
            point((1, 0, 0)),
        )
        is None
    )


def test_wider_secant_can_see_both_legs_of_a_turn():
    path = [point(q) for q in ((0, 0, 0), (1, 0, 0), (2, 0, 0), (2, 2, 0))]
    course = review.Course(path)
    start, stop = (point(q) for q in ((1, 0, 0), (2, 0, 0)))
    assert course.chord(1, F(1, 2)) == (start, stop)
    assert course.chord(1, F(3, 2)) == (path[0], point((2, 1, 0)))
    assert course.chord(1, F(4)) == (path[0], path[-1])


def test_equal_depth_and_width_on_the_same_carrier_remain_unresolved():
    model = slot.fixture('boundary', slot.PROBES[0])
    z = model.domain.upper[2] - model.probe / 2
    a, b = (point((x, 0, z)) for x in (F(-1, 32), F(1, 32)))
    path = [a, b]
    span = review.local._measure_spans(model, path, model.probe)
    (row,) = review.measure(model, span, z, model.probe)['spans']
    assert row['shape'] == 'unresolved'


def test_coplanar_window_pairs_have_different_connection_depths():
    evidence = review.window_comparison()
    assert evidence['slot']['pairs'] == 15
    assert evidence['slot']['roof_paths_open'] == 0
    assert evidence['slot']['paths_open'] == 15
    assert F(evidence['slot']['depth_upper_nm']) == slot.H / 8
    assert F(evidence['u']['depth_nm'][0]) > F(1, 2)


def test_review_recovers_local_shape_without_selecting_a_scale():
    archive = _read(
        slot.CASE / 'course_review_v1.json.gz',
        '7916efe337beb8b67074d63ab15a54534f847d3b43ed471dbad05e29a5d68f9d',
    )
    trenches = archive['trenches']
    for row in trenches['shallow']:
        for scale in row['scales'].values():
            assert [r['shape'] for r in scale['runs']] == ['groove_candidate']
            assert any(s['shape'] == 'unresolved' for s in scale['spans'])
    for row in trenches['boundary']:
        assert all(not s['runs'] for s in row['scales'].values())
    largest = trenches['deep'][-1]['scales']
    assert largest['1']['runs'] and largest['2']['runs'] and not largest['4']['runs']
    assert sum(s['status'] == 'blocked_chord' for s in largest['4']['spans']) == 2
    for row in archive['bent']:
        for scale in row['scales'].values():
            assert [r['shape'] for r in scale['runs']] == ['groove_candidate']
            dx, dy, _ = map(F, scale['spans'][0]['direction'])
            assert dx > abs(dy)
            dx, dy, _ = map(F, scale['spans'][-1]['direction'])
            assert dy > abs(dx)
    assert archive['corner_carrier_planes'] == [3, 1]
    assert archive['windows'] == review.window_comparison()
