from fractions import Fraction

from devtools.benchlab import two_offset_windows
from devtools.benchlab.neck_control_predictions import model as parent


def test_two_offset_windows_preserve_the_parent_hull_and_use_two_distinct_apertures():
    probe = 0.09375
    base = parent('long_arm', probe)
    source = two_offset_windows.model(probe)
    assert base.domain == source.domain
    pairs = list(zip(base.atoms, source.atoms, strict=True))
    assert all(a.source_id == b.source_id for a, b in pairs)
    moved = {
        (a.center[0], b.center[1] - a.center[1])
        for a, b in pairs
        if a.center != b.center
    }
    assert moved == {
        (Fraction(1, 4), Fraction(5, 128)),
        (-Fraction(1, 4), -Fraction(7, 128)),
    }
    assert sum(a.center != b.center for a, b in pairs) == 16
    assert sum(a.radius != b.radius for a, b in pairs) == 1
