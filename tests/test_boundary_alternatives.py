"""Control equality and strict changes of support on one physical arrangement."""

from fractions import Fraction as F

from devtools.benchlab.boundary_alternatives import compare
from devtools.benchlab.section_partition_study import _capture
from devtools.benchlab.wide_side_window import fixture
from devtools.reference_validator.model import point


def test_a_wide_window_and_a_shifted_separator_have_different_extents():
    model, _ = fixture('wide')
    topo, _, (channel,) = _capture(model, 'python')
    north = (0, 1, 0)
    positions = {
        'left': [(point((-F(1, 4), F(1, 4), 0)), north)],
        'right': [(point((0, F(1, 4), 0)), north)],
        'higher': [(point((-F(1, 4), F(5, 16), 0)), north)],
        'unavailable': [(point((0, 5, 0)), north)],
    }
    report = compare(
        topo,
        channel,
        model,
        positions,
        {'distal': point((F(1, 4), F(1, 2), 0))},
        measure=True,
        check_reference=False,
    )
    reports = report['candidates']
    assert reports['left']['blocked_portals'] == reports['right']['blocked_portals']
    assert reports['unavailable']['unavailable_sections'] == [0]
    pairs = {(v['left'], v['right']): v for v in report['comparisons']['distal']}
    assert pairs['left', 'right']['support'] == 'equal'
    different = pairs['higher', 'left']
    assert different['support'] == 'proper_subset'
    assert list(map(F, different['volume']['symmetric_difference']))[0] > 0
    assert different['volume']['only_left'] == ['0', '0']
