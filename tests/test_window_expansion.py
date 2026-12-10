from fractions import Fraction

import pytest


def test_window_expansion_reduces_only_the_registered_flanks():
    from devtools.benchlab.neck_control_predictions import model as straight
    from devtools.benchlab.window_expansion import model

    base = straight('long_arm', 0.09375)
    for state, coordinates in (
        ('one_flank', {(Fraction(1, 2), Fraction(1, 4), 0)}),
        ('both_flanks', {(Fraction(1, 2), Fraction(sign, 4), 0) for sign in (-1, 1)}),
    ):
        treatment = model(state, 0.09375)
        assert treatment.domain == base.domain and treatment.probe == base.probe
        changed = set()
        for a, b in zip(treatment.atoms, base.atoms, strict=True):
            assert a.source_id == b.source_id and a.center == b.center
            if a.radius != b.radius:
                assert a.radius * 2 == b.radius == Fraction(1, 8)
                changed.add(a.center)
        assert changed == coordinates
    with pytest.raises(ValueError, match='Unknown'):
        model('moving_window', 0.09375)
