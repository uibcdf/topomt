from fractions import Fraction

import pytest


def test_offset_translates_only_eight_gate_atoms():
    from devtools.benchlab.offset_window import model

    base = model('straight', 0.09375)
    offset = model('offset', 0.09375)
    assert offset.domain == base.domain
    changed = []
    for a, b in zip(base.atoms, offset.atoms, strict=True):
        assert a.source_id == b.source_id and a.radius == b.radius
        if a.center != b.center:
            assert a.center[0] == b.center[0] == Fraction(1, 4)
            assert b.center[1] - a.center[1] == Fraction(1, 16)
            assert a.center[2] == b.center[2]
            changed.append(a.center)
    assert len(changed) == 8
    with pytest.raises(ValueError, match='Unknown'):
        model('other', 0.09375)
