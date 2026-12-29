"""Do the complete column barriers separate two occupied interiors?"""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import fold_roof_reference as ref
from devtools.benchlab import roof_voids as study
from devtools.benchlab.asymmetric_chamber import _read


def test_exposed_station_can_be_excluded_below_a_free_hull_point():
    model = study.trench()
    positions = study.roof._stations(model)
    p = positions['exposed_station']
    assert study.point_is_free(replace(model, probe=study.SMALL), p)
    assert not study.point_is_free(model, p)
    assert study.point_is_free(model, positions['exit'])
    assert study.expected_access('exposed', study.LARGE) == 'excluded'
    assert study.expected_access('exposed', study.SMALL) == 'open'


def test_barriers_are_proved_by_full_columns_at_the_upper_cut_only():
    model = study.trench()
    proof = study.barriers(model)
    assert len(proof) == 3
    assert all(F(m) > 0 for m in proof.values())
    with pytest.raises(ValueError):
        study.barriers(replace(model, probe=study.SMALL))
    with pytest.raises(ValueError):
        study.barriers(
            replace(model, atoms=tuple(a for a in model.atoms if a.source_id != 245))
        )


def test_witnesses_separate_the_inventory_by_owners_and_opening():
    assigned = {
        'a': dict(feature_id='V-1', mouths={}),
        'b': dict(feature_id='V-2', mouths={}),
        'c': dict(feature_id='P-1', mouths={'patch': 'M-1'}),
    }
    regions = {k: set(r['mouths']) for k, r in assigned.items()}
    study.check_owners(assigned, regions, {'V-1', 'V-2', 'P-1'}, {'M-1'})
    for bad in [
        dict(assigned, b=assigned['a']),
        dict(assigned, c=dict(feature_id='P-1', mouths={})),
    ]:
        with pytest.raises(ArithmeticError):
            study.check_owners(bad, regions, {'V-1', 'V-2', 'P-1'}, {'M-1'})


def test_frozen_pair_accounts_for_every_owner_and_the_single_opening():
    report = _read(
        ref.ROOT / 'roof_voids_v1.json.gz',
        '5c1f20045da1e12527e767aa7112733470079344995fe8c8f4db3b62978d823b',
    )
    assert report['model_sha256'] == study.trench().digest
    assert report['replay_sha256'] == study.REPLAY
    assert report['protocol_sha256'] == study.PROTOCOL
    small, large = report['cuts']
    for cut, radius in zip((small, large), (study.SMALL, study.LARGE), strict=True):
        assert F(cut['probe_nm']) == radius
        for name, row in cut['readings'].items():
            assert row['access'] == study.expected_access(name, radius)
            assert (row['feature_id'] is None) == (row['access'] == 'excluded')
    for name in ('left', 'right', 'exposed'):
        assert small['readings'][name]['feature_id'] == small['hull']['feature_id']
    hull = large['hull']
    closed = {large['readings'][k]['feature_id'] for k in ('left', 'right')}
    assert len(closed) == 2 and hull['feature_id'] not in closed
    by_parent = {
        r['feature_id']: list(r['mouths'].values())
        for r in large['assignment'].values()
    }
    assert by_parent == {**{k: [] for k in closed}, hull['feature_id']: [hull['mouth']]}
