import gzip
import json
from fractions import Fraction
from hashlib import sha256
from itertools import product

import pytest


def test_registered_elbows_move_one_arm_on_the_same_lattice():
    from devtools.benchlab.four_window_elbows import config, model

    cfg = config()
    sites = list(product(range(-4, 5), range(-2, 3), range(-1, 2)))
    h = Fraction(1, 4)
    for state, k in [('near_elbow', 2), ('far_elbow', 3)]:
        source = model(state, cfg['probe_radii_nm'][0])
        holes = {(i, 0, 0) for i in range(-4, k + 1)}
        holes |= {(0, j, 0) for j in range(-2, 3)} | {(k, j, 0) for j in (1, 2)}
        assert [a.source_id for a in source.atoms] == [
            i for i, p in enumerate(sites) if p not in holes
        ]
        for a in source.atoms:
            p = sites[a.source_id]
            assert a.center == tuple(h * v for v in p)
            assert a.radius == (h / 4 if p[:2] == (0, 0) else h / 2)
        assert source.domain.lower == (-1, -2 * h, -h)
        assert source.domain.upper == (1, 2 * h, h)
    with pytest.raises(ValueError, match='Unknown'):
        model('straight', cfg['probe_radii_nm'][0])


def test_two_distinct_outlets_on_the_same_face_and_strict_polyline():
    from devtools.benchlab.elbow_evaluation import landmarks, paths_are_free
    from devtools.benchlab.four_window_elbows import model

    for state, east in [('near_elbow', Fraction(1, 2)), ('far_elbow', Fraction(3, 4))]:
        box, paths, necks = landmarks(state)
        assert paths['north'][-1] == (0, Fraction(1, 2), 0)
        assert paths['turned'] == [(0, 0, 0), (east, 0, 0), (east, Fraction(1, 2), 0)]
        assert necks['east'] == (Fraction(1, 4), 0, 0)
        assert box.upper == (Fraction(1, 4),) * 3
        assert all(paths_are_free(model(state, 0.09375), paths).values())
        assert not any(paths_are_free(model(state, 0.125), paths).values())


def test_central_arm_and_mixed_support_need_certified_bounds():
    from devtools.benchlab.elbow_evaluation import location

    def measured(inside, outside):
        return dict(status='measured', captured=inside, excess=outside)

    assert location(measured(['1', '2'], ['0', '0'])) == 'central'
    assert location(measured(['0', '0'], ['1', '2'])) == 'arm'
    assert location(measured(['1', '2'], ['1', '2'])) == 'mixed'
    assert location(measured(['1', '2'], ['0', '1/10000000'])) == 'unresolved'
    assert location(dict(status='unresolved_split_carriers')) == 'unresolved'


def test_changed_balls_cannot_reach_open_center_but_contact_is_inconclusive():
    from dataclasses import replace

    from devtools.benchlab.elbow_evaluation import changed_balls_clear_box, landmarks
    from devtools.benchlab.four_window_elbows import model

    box = landmarks('near_elbow')[0]
    a, b = [model(s, 0.09375) for s in ('near_elbow', 'far_elbow')]
    proof = changed_balls_clear_box(a, b, box)
    assert proof['certified'] and proof['changed_atoms'] == 5
    assert Fraction(proof['min_distance_squared_nm2']) == Fraction(1, 16)
    # At contact this sufficient test can no longer exclude a boundary effect.
    closed = [replace(source, probe=Fraction(1, 8)) for source in (a, b)]
    assert not changed_balls_clear_box(*closed, box)['certified']


def test_saved_bends_check_distinct_mouths_closed_identity_and_each_tie():
    from devtools.benchlab.elbow_evaluation import PREDICTIONS
    from devtools.benchlab.four_window_elbows import (
        CASE,
        INPUT,
        PROTOCOL,
        config,
        model,
    )

    pred = (CASE / 'elbow_predictions_v1.json.gz').read_bytes()
    reference = (CASE / 'elbow_reference_v1.json.gz').read_bytes()
    p, r = [json.loads(gzip.decompress(raw)) for raw in (pred, reference)]
    scores = json.loads((CASE / 'elbow_scores_v1.json').read_bytes())
    assert (
        sha256(pred).hexdigest()
        == PREDICTIONS
        == r['predictions_sha256']
        == scores['predictions_sha256']
    )
    assert sha256(reference).hexdigest() == scores['reference_sha256']
    assert p['input_sha256'] == r['input_sha256'] == INPUT
    assert p['protocol_sha256'] == r['protocol_sha256'] == PROTOCOL
    assert (
        p['calibration_predictions_sha256']
        == config()['calibration_predictions_sha256']
    )
    assert scores['common_open_chamber']['certified']
    zero = ['0', '0']
    for state, closed_count, exterior in [('near_elbow', 8, 2), ('far_elbow', 9, 0)]:
        pred_row, ref, outcome = (record['states'][state] for record in (p, r, scores))
        assert outcome['status'] == pred_row['status'] == 'selected'
        assert ref['four_open_paths'] and all(ref['closed_central_boundaries'])
        opened, *closed = ref['cuts']
        assert (
            opened['hull']['locations']['north']['opening']
            != opened['hull']['locations']['turned']['opening']
        )
        assert all(
            c['hull']['regions'] == closed_count and c['central']['regions'] == 1
            for c in closed
        )
        assert all(c['incidence_agrees'] for c in outcome['checks'])
        assert all(c['identity_agrees'] for c in outcome['checks'][1:])
        tied = outcome['ties']
        assert set(tied) == set(pred_row['signatures'])
        assert sum(v['equal_vote'] for v in tied.values()) == 2
        assert sum(v['location'] == 'arm' for v in tied.values()) == exterior
        atom_y = {
            a.source_id: a.center[1] for a in model(state, opened['probe_nm']).atoms
        }
        window_y = Fraction(1 if state == 'near_elbow' else -1, 4)
        for i, v in tied.items():
            assert len(set(v['source_atom_ids'])) == 4
            if v['equal_vote']:
                assert v['location'] == 'central' and v['score']['excess'] == zero
                assert pred_row['signatures'][i]['relative'] == [-1, 3, 3, 5]
                assert sorted(
                    abs(atom_y[j] - window_y) for j in v['source_atom_ids']
                ) == [0, 0, 0, Fraction(1, 4)]
            else:
                assert v['relative_vote']['arm'] < v['relative_vote']['central']
                assert v['location'] == 'arm' and v['score']['captured'] == zero
        measured = outcome['scores']
        assert (
            measured['relative_or_tied']['missed']
            == measured['relative_or_tied']['excess']
            == zero
        )
        assert Fraction(measured['relative']['missed'][0]) > 0
