"""Require per-owner agreement even when aggregate counts agree."""

from copy import deepcopy

import pytest

from devtools.benchlab import layer_replay as replay


def test_matching_counts_do_not_permit_a_lost_region_or_crossed_entrance():
    rows = [
        dict(component_id=2, feature_id='POC-2', opening_ids=[1]),
        dict(component_id=1, feature_id='POC-1', opening_ids=[2]),
    ]
    components = [dict(id=1, opening_ids=[2]), dict(id=2, opening_ids=[1])]
    replay.match(rows, components)
    for field in ('component_id', 'feature_id', 'opening_ids'):
        broken = deepcopy(rows)
        broken[0][field] = broken[1][field]
        with pytest.raises(ArithmeticError):
            replay.match(broken, components)
    with pytest.raises(ArithmeticError):
        replay.match(
            [dict(component_id=2, feature_id='POC-2', opening_ids=[1, 1]), rows[1]],
            components,
        )
    with pytest.raises(ArithmeticError):
        replay.match(rows[:1], components)


def test_one_owner_can_have_more_physical_exits_than_public_mouths():
    replay.match(
        [dict(component_id=1, feature_id='PER-1', opening_ids=[3, 1, 2])],
        [dict(id=1, opening_ids=[1, 2, 3])],
    )
    replay.match([], [])


def test_incomplete_landmarks_cannot_replace_an_archived_panel(monkeypatch, tmp_path):
    import json

    from devtools.benchlab.layer_reference import local_reference

    case = 'pathological_packed_blob_loose'
    local = local_reference(case)
    (tmp_path / case).mkdir()
    (tmp_path / case / 'reference_v1.json').write_text(json.dumps(local))
    monkeypatch.setattr(replay, 'STUDIES', tmp_path)
    with pytest.raises(ValueError, match='layer receipt'):
        replay.read(case)


def test_local_replay_rejects_modified_evidence_before_running_dfnd(monkeypatch):
    from devtools.benchlab.layer_reference import local_reference

    local = local_reference('pathological_packed_blob_loose')
    local['hull_sha256'] = 'changed'
    monkeypatch.setattr(replay, 'run_pdb', lambda *a, **kw: pytest.fail('ran DFND'))
    with pytest.raises(ValueError, match='landmark reference'):
        replay.replay(local)


def test_a_clear_external_point_is_not_an_interior_pocket():
    from devtools.benchlab.layer_reference import local_reference

    row = local_reference('swiss_cheese_sparse')
    assert all(r['free_in_space'] for r in row['positions'])
    assert [i for i, r in enumerate(row['positions']) if r['hull'] == 'outside'] == [
        17,
        23,
        25,
        26,
    ]
    assert row['topology_complete'] is False
    assert 'regions' not in row


def test_local_reception_rejects_merged_layers_even_with_three_parents():
    ids = [dict(component_id=k, feature_id=f'VOI-{k}') for k in [10, 11, 12]]
    replay.check_separation('onion_shells_3', ids)
    replay.check_separation('two_chambers_septum', [ids[0], {}, ids[1]])
    with pytest.raises(ArithmeticError):
        replay.check_separation('onion_shells_3', [ids[0], ids[0], ids[1], ids[2]])
    with pytest.raises(ArithmeticError):
        replay.check_separation('two_chambers_septum', [ids[0], {}, ids[0]])


def test_separate_physical_landmarks_do_not_confuse_blocked_with_outside():
    rows = [
        dict(component_id=2, feature_id='VOI-2'),
        dict(component_id=1, feature_id='VOI-1'),
    ]
    hit = dict(fit='free', access='enclosed', component_id=1, feature_id='VOI-1')
    replay.check_landmark(dict(state='free', region=1), hit, rows)
    with pytest.raises(ArithmeticError):
        replay.check_landmark(dict(state='free', region=0), hit, rows)
    blocked = dict(fit='overlap', access='excluded', component_id=None, feature_id=None)
    replay.check_landmark(dict(state='blocked', region=None), blocked, rows)
    with pytest.raises(ArithmeticError):
        replay.check_landmark(dict(state='outside_domain', region=None), blocked, rows)
