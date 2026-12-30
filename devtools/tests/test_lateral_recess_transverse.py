from fractions import Fraction as F

from devtools.benchlab import lateral_recess_transverse as trial
from devtools.benchlab.lateral_reference import positions
from devtools.benchlab.trench_recess import PROBES, fixture
from devtools.reference_validator.verify.geometry import point_is_free


def test_clear_course_prism_and_blocked_neck_use_same_centers():
    prism = trial.course_prism()
    for probe in PROBES[:3]:
        model = fixture('lateral', probe)
        assert trial.prism_margin(model) > 0
        assert point_is_free(model, positions()['recess'])
        assert point_is_free(model, positions()['neck']) == (probe < F(1, 8))
    assert prism.lower[0] == F(-1, 2) and prism.upper[0] == F(1, 2)
