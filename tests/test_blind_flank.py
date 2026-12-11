from fractions import Fraction


def test_blind_flank_removes_one_atom_and_preserves_the_hull():
    from devtools.benchlab.blind_flank import model
    from devtools.benchlab.neck_control_predictions import model as straight

    base = straight('long_arm', 0.09375)
    branch = model(0.09375)
    (removed,) = set(base.atoms) - set(branch.atoms)
    assert removed.center == (Fraction(1, 2), Fraction(1, 4), 0)
    assert removed.radius == Fraction(1, 8)
    assert branch.atoms == tuple(a for a in base.atoms if a != removed)
    assert branch.domain == base.domain
    assert branch.probe == base.probe
