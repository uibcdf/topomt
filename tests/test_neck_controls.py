import gzip
import json
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product

from devtools.benchlab import neck_control_predictions as experiment


def test_equal_volumes_can_differ_on_overlaid_cube_triangulations():
    from devtools.benchlab.neck_control_scores import _common_overlay
    from devtools.reference_validator.model import Atom, Box, Model, point
    from devtools.reference_validator.verify._interval import _exact

    sites = list(product((0, 1), repeat=3))
    source = Model(
        tuple(Atom(i, point(p), Fraction()) for i, p in enumerate(sites)),
        Fraction(),
        Box(point((0, 0, 0)), point((1, 1, 1))),
        '0' * 64,
        interpretation='received_binary64_nm',
    )
    left = {}
    for i, axes in enumerate(permutations(range(3))):
        site = [0, 0, 0]
        ids = [0]
        for axis in axes:
            site[axis] = 1
            ids.append(sites.index(tuple(site)))
        left[i] = tuple(ids)
    right = {i: tuple(v ^ 4 for v in row) for i, row in left.items()}
    weights = _common_overlay(source, source, left, right)
    # Tetrahedra 0 occupy x >= y >= z and 1-x >= y >= z. Their intersection
    # integrates to 1/24 and each occupies 1/6 of the unit cube.
    shared = weights[0, 0]
    different = sum(
        (v for (a, b), v in weights.items() if (a == 0) != (b == 0)), _exact(0)
    )
    for found, exact in [(shared, Fraction(1, 24)), (different, Fraction(1, 4))]:
        assert found.lower <= exact <= found.upper
        assert found.upper - found.lower < Fraction(1, 10**12)


def test_saved_controls_distinguish_closure_from_open_boundary_transfer():
    from devtools.benchlab.neck_control_reference import PREDICTIONS

    case = experiment.CASE
    predictions = (case / 'neck_predictions_v1.json.gz').read_bytes()
    reference = (case / 'neck_reference_v1.json.gz').read_bytes()
    p = json.loads(gzip.decompress(predictions))
    r = json.loads(gzip.decompress(reference))
    scores = json.loads((case / 'neck_scores_v1.json').read_bytes())
    assert (
        sha256(predictions).hexdigest()
        == PREDICTIONS
        == r['predictions_sha256']
        == scores['predictions_sha256']
    )
    assert sha256(reference).hexdigest() == scores['reference_sha256']
    assert p['protocol_sha256'] == r['protocol_sha256'] == experiment.PROTOCOL
    zero = ['0', '0']
    for state, expected in zip(
        experiment.STATES, ([7, 7], [6, 7], [8, 8]), strict=True
    ):
        row = scores['states'][state]
        cuts = r['states'][state]['cuts']
        tips = [
            v['opening']
            for k, v in cuts[0]['hull']['locations'].items()
            if k != 'center'
        ]
        assert None not in tips and len(set(tips)) == cuts[0]['hull']['openings'] == 4
        assert [v['hull']['regions'] for v in cuts[1:]] == expected
        assert all(
            v['geometry']['outside_arm_strips_covered']
            and all(v['geometry']['intact_window_tiles'].values())
            for v in cuts
        )
        assert cuts[1]['geometry']['strict_segment_past_old_neck'] == (
            state == 'moved_neck'
        )
        assert all(v['incidence_agrees'] for v in row['checks'])
        assert all(v['identity_agrees'] for v in row['checks'][1:])
        assert row['scores']['relative_or_tied']['total_nm3']['error'] == zero
        assert all(v['status'] == 'measured' for v in row['scores'].values())
        if state != 'baseline':
            assert Fraction(row['scores']['nearer']['total_nm3']['error'][0]) > 0
            assert Fraction(row['scores']['raw']['total_nm3']['error'][0]) > 0
    moved = scores['states']['moved_neck']
    assert moved['checks'][2]['central_regions'] == 2
    strip = r['states']['moved_neck']['sections']['east_strip']['volume_nm3']
    recovered = moved['scores']['nearer']['selected_in_section_nm3']['east_strip']
    assert max(map(Fraction, (recovered[0], strip[0]))) <= min(
        map(Fraction, (recovered[1], strip[1]))
    )
    old_profiles = p['states']['long_arm']['votes']['relative']
    assert sum(v['central'] == v['arm'] for v in old_profiles.values()) == 2
    overlap = scores['baseline_vs_long_arm']
    assert all(v['extension_nm3'] == zero for v in overlap.values())
    assert overlap['relative_or_tied']['symmetric_difference_nm3'] == zero
    assert Fraction(overlap['nearer']['symmetric_difference_nm3'][0]) > 0
    assert Fraction(overlap['relative']['symmetric_difference_nm3'][0]) > 0


def test_partial_carriers_withhold_a_spatial_score():
    from devtools.benchlab.neck_control_scores import carrier_mask

    groups = {2: {5, 6}, 3: {9}}
    assert carrier_mask([5], groups) is None
    assert carrier_mask([5, 6], groups) == {2}
    assert carrier_mask([], groups) == set()


def test_scoring_strip_switches_owner_only_when_the_neck_moves():
    from devtools.benchlab.neck_control_reference import sections

    boxes = []
    for state in experiment.STATES:
        bins = sections(state, experiment.model(state, 0.09375))
        box, arm, central = bins['east_strip']
        assert arm == 'east' and central == (state == 'moved_neck')
        assert ('east_extension' in bins) == (state == 'long_arm')
        boxes.append(box)
    assert boxes[0] == boxes[1] == boxes[2]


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
