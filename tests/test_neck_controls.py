from fractions import Fraction

from devtools.benchlab import neck_control_predictions as experiment


def test_reference_geometry_changes_one_end_and_preserves_original_atom_ids():
    base, moved, long = [experiment.model(s, 0.125) for s in experiment.STATES]
    assert (len(base.atoms), len(moved.atoms), len(long.atoms)) == (94, 94, 108)
    assert base.atoms == long.atoms[:94] and base.domain == moved.domain
    assert long.domain.upper[0] - base.domain.upper[0] == Fraction(1, 4)
    differences = [
        (a, b) for a, b in zip(base.atoms, moved.atoms, strict=True) if a != b
    ]
    assert len(differences) == 2
    assert all(
        a.source_id == b.source_id and a.center == b.center and a.radius == 2 * b.radius
        for a, b in differences
    )


def test_profile_classifier_exposes_equal_distances_and_unlabeled_mouths():
    fields = {9: {1: 3, 2: 7}, 8: {1: 6, 2: 5}, 4: {1: 7, 2: 9}, 3: {1: 2, 2: 4}}
    raw, relative = experiment.profiles(fields, {1}, 2)
    assert raw == [4, 5, 7, 9] and relative == [-1, 2, 2, 4]
    assert experiment.profiles(dict(reversed(list(fields.items()))), {1}, 2) == (
        raw,
        relative,
    )
    scores = experiment.class_distances([1, 3], {'central': [[1, 2]], 'arm': [[2, 3]]})
    assert scores == {'central': 1, 'arm': 1}
