"""Keep the registered outcomes distinct from the topology check."""

from collections import Counter
from fractions import Fraction as F

import pytest

from devtools.benchlab import window_side_evaluation as review
from devtools.benchlab import window_sides as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_boundary_reference import _native, _serial_landmarks


def test_scores_retain_the_short_arm_and_provenance(tmp_path):
    saved = review.predictions()
    report = review.score(saved)
    assert len(report) == 19 and sum(map(len, report.values())) == 26
    assert report['short']['east']['outcomes'] == ['match', 'missing', 'missing']
    assert report['tube']['east']['outcomes'] == ['abstain'] * 3
    changed = tmp_path / 'altered.gz'
    changed.write_bytes(b'not the archive')
    with pytest.raises(ValueError, match='digest'):
        review.predictions(changed)


def test_distal_edit_changes_only_the_outer_box_of_the_second_plane():
    cases = review.predictions()['cases']
    cache: dict = {}
    for name in ('extended', 'both'):
        current = study.profile(
            study.matched()[name],
            'east',
            [study.H, 2 * study.H, 3 * study.H],
            2 * study.PROBE,
            cache,
        )
        assert current == cases[name]['arms']['east']['3/16']
    a, b = (cases[k]['arms']['east']['3/16'] for k in ('extended', 'both'))
    assert (a['selected_nm'], b['selected_nm']) == ('1/4', '1/2')
    p, q = a['planes'], b['planes']
    assert p[0] == q[0] and p[1]['inner'] == q[1]['inner']
    assert F(p[1]['outer']['volume_nm3'][0]) > F(q[1]['outer']['volume_nm3'][1])
    assert F(p[1]['contrast'][1]) < F(p[0]['contrast'][0]) < F(q[1]['contrast'][0])


def test_shared_free_space_on_the_five_meshes_has_common_volume_bounds():
    cases = review.predictions()['cases']
    meshes = [
        cases[name]['arms']
        for name in ('original', *study.branch_mesh.spec()['single_insertions'])
    ]
    for arm, primary in [('north', '1/4'), ('east', '1/4')]:
        assert meshes[0][arm]['3/16']['selected_nm'] == primary
        for length in map(str, study.LENGTHS):
            rows = [m[arm][length] for m in meshes]
            assert len({(r['status'], r['selected_nm']) for r in rows}) == 1
            for planes in zip(*(r['planes'] for r in rows), strict=True):
                for side in ('inner', 'outer'):
                    intervals = [list(map(F, p[side]['volume_nm3'])) for p in planes]
                    assert max(lo for lo, _ in intervals) <= min(
                        hi for _, hi in intervals
                    )


def test_shortest_west_decision_has_a_resolved_sign():
    rows = review.predictions()['cases']['offset_pair']['arms']['west']
    p = rows['3/32']['planes'][0]
    lo, hi = map(F, p['contrast'])
    assert F(3, 100000) < lo <= hi < F(4, 100000)
    assert rows['3/32']['selected_nm'] == '1/4'


def test_frozen_transfer_and_scale_dependence():
    data = _read(
        study.CASE / 'window_side_checks_v1.json.gz',
        'e9cc72d676a84ac606ba5abf0fd128c6c71efea021de516c3dac9bce0ae5b36e',
    )
    assert data['scientific_attribution']['references']
    assert data['pairs_sha256'] == review.PAIRS
    assert data['cases'] == review.score(review.predictions())
    model = study.transfer()
    check = data['transfer']
    assert check['hull']['model_sha256'] == model.digest
    assert check['qualified_geometry'] and check['native_agrees']
    assert _native(model, _serial_landmarks(model)[1]) == check['dfnd']
    assert check['dfnd']['public_families'] == {'channel': 1, 'mouth': 4}
    assert data['cases']['transfer']['east']['choices_nm'] == ['1/4', '1/4', '1/2']
    rows = [a for n, c in data['cases'].items() if n != 'tube' for a in c.values()]
    assert Counter(a['outcomes'][2] for a in rows) == {
        'match': 16,
        'miss': 8,
        'missing': 1,
    }
    assert Counter(a['outcomes'][2] for a in rows if a['stable']) == {
        'match': 1,
        'miss': 3,
    }


def test_strict_shape_and_volume_choices_disagree_on_the_shared_panel():
    scores = review.score(review.predictions())
    shape = _read(study.CASE / 'window_shape_v1.json.gz', review.SHAPE)
    comparisons = Counter(
        (row['rule'], row['matches'], scores[n][arm]['outcomes'][2])
        for n, c in shape['cases'].items()
        for arm, row in c['arms'].items()
    )
    assert comparisons == {
        ('strict', True, 'miss'): 7,
        ('strict', False, 'match'): 1,
        ('tie', True, 'match'): 11,
        ('tie', False, 'match'): 1,
        ('tie', True, 'miss'): 1,
    }
