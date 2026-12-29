"""Match a point to its descendant at the same probe and in the same capture."""

from copy import deepcopy
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import well_anchor_ownership as study
from devtools.benchlab import well_anchor_reference as ref
from devtools.benchlab import well_collar as wells
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.well_anchor_ownership import match_owner


def _sibling():
    # Deliberately give the siblings equal volumes.
    parts = {
        cid: dict(
            component_key=f'key-{cid}',
            reference_id=f'REG-{cid}',
            feature_id=f'VOI-{cid}',
            volume_nm3=['1/10', '1/10'],
            opening_ids=[],
        )
        for cid in (1, 2)
    }
    sample = dict(
        result_key='current',
        component_id=2,
        component_key='key-2',
        feature_id='VOI-2',
        feature_type='void',
        reporting='registered',
        openings={},
        access='enclosed',
        fit='free',
    )
    return sample, parts


def test_identical_volumes_cannot_hide_a_sibling_swap():
    sample, parts = _sibling()
    assert match_owner(sample, 'current', parts, 'REG-2') == []
    with pytest.raises(ArithmeticError):
        match_owner(sample, 'current', parts, 'REG-1')


@pytest.mark.parametrize(
    ('field', 'value'),
    [
        ('result_key', 'other'),
        ('component_key', 'key-1'),
        ('feature_id', 'VOI-1'),
        ('openings', None),
        ('openings', {1: dict(mouth_id='MOU-1')}),
        ('feature_type', 'pocket'),
        ('reporting', 'unregistered'),
        ('fit', 'contact'),
        ('access', 'open'),
        ('component_id', None),
    ],
)
def test_mismatched_point_cannot_inherit_the_selected_volume(field, value):
    sample, parts = _sibling()
    sample[field] = value
    with pytest.raises(ArithmeticError):
        match_owner(sample, 'current', parts, 'REG-2')


def test_missing_exterior_differs_from_missing_assignment():
    sample, parts = _sibling()
    sample.update(
        feature_type='pocket',
        access='open',
        openings={7: dict(mouth_id='MOU-1')},
        feature_id='POC-1',
    )
    parts[2].update(opening_ids=[7], feature_id='POC-1')
    assert match_owner(sample, 'current', parts, 'REG-2') == ['MOU-1']
    wrong = deepcopy(sample)
    wrong['openings'] = {8: dict(mouth_id='MOU-1')}
    with pytest.raises(ArithmeticError):
        match_owner(wrong, 'current', parts, 'REG-2')
    sample.update(
        component_id=None,
        component_key=None,
        feature_id=None,
        feature_type=None,
        reporting=None,
        fit='contact',
        access='excluded',
        openings=None,
    )
    assert match_owner(sample, 'current', parts, None) is None
    sample['openings'] = {}
    with pytest.raises(ArithmeticError):
        match_owner(sample, 'current', parts, None)


@pytest.mark.parametrize('case', wells.CASES)
def test_all_profiles_have_independent_owners_and_account_for_each_descendant_once(
    case,
):
    result = study.receipt(case)
    assert result['backends'] == ['python', 'rust']
    assert (
        sha256((wells.CASE / 'anchor_ownership_protocol.md').read_bytes()).hexdigest()
        == result['protocol_sha256']
    )
    assert result['positions_nm'] == {
        k: list(map(str, p)) for k, p in ref.ANCHORS.items()
    }
    old = _read(wells.CASE / f'{case}_v1.json.gz', result['profiles_sha256'])
    volumes = _read(
        wells.CASE / f'{case}_volume_partition_v1.json.gz', result['volumes_sha256']
    )
    supplement = _read(
        wells.CASE / f'{case}_anchor_reference_v1.json.gz', result['supplement_sha256']
    )
    study._compare_previous(result, old, volumes)
    original = result['selections']['initial_pocket']
    assert len({row['result_key'] for row in result['cuts']}) == 8
    for r, row, balance in zip(
        ref.PROBES, result['cuts'], original['cuts'], strict=True
    ):
        assert row['probe_nm'] == balance['probe_nm'] == str(r)
        assert row['result_key'] == balance['result_key']
        assert row['dry_cells'] > 0 and row['wet_key'] != row['dry_key']
        reference = (volumes['reference'] | supplement['reference'])[str(r)]
        assert row['model_sha256'] == reference['model_sha256']
        assert row['topology_sha256'] == reference['topology_sha256']
        parts = {c['component_key']: c for c in balance['components']}
        assert len(parts) == len(balance['components']) == reference['regions']
        assert set(row['anchors']) == set(ref.ANCHORS)
        for name, p in row['anchors'].items():
            if name in reference['locations']:
                assert p['reference_id'] == reference['locations'][name]['region']
            if p['access'] == 'excluded':
                assert p['parent_id'] is p['reference_id'] is p['mouth_ids'] is None
            else:
                c = parts[p['component_key']]
                assert (p['parent_id'], p['reference_id'], p['opening_ids']) == (
                    c['feature_id'],
                    c['reference_id'],
                    c['opening_ids'],
                )
                assert p['mouth_ids'] == (['MOU-1'] if p['access'] == 'open' else [])
        assert {
            a['component_key'] for a in row['anchors'].values() if a['component_key']
        } == set(parts)
        lo, hi = [
            sum(col)
            for col in zip(
                *(map(F, p) for p in balance['starting_fraction'].values()), strict=True
            )
        ]
        assert lo <= 1 <= hi


def test_upper_selection_follows_the_displaced_point_past_the_id_swap():
    result = study.receipt('collar')
    cut, extra, later, dry = result['cuts'][-4:]
    initial, remaining, lost, empty = result['selections']['upper_void']['cuts']
    assert (
        cut['anchors']['upper']['parent_id']
        == initial['components'][0]['feature_id']
        == 'VOI-1'
    )
    assert extra['anchors']['upper']['fit'] == 'overlap'
    (survivor,) = remaining['components']
    assert extra['anchors']['displaced']['component_key'] == survivor['component_key']
    assert survivor['feature_id'] == 'VOI-2'
    assert (
        extra['anchors']['interlayer']['parent_id']
        == later['anchors']['interlayer']['parent_id']
        == 'VOI-1'
    )
    assert lost['components'] == empty['components'] == []
    assert not any(p['component_key'] for p in dry['anchors'].values())
    lo, hi = map(F, remaining['starting_fraction']['enclosed'])
    assert F('0.09029') < lo <= hi < F('0.09030')
    # The roles of the two fixed positions reverse in the uniform control.
    other = study.receipt('uniform')['cuts'][-2]['anchors']
    assert other['upper']['access'] == 'enclosed'
    assert other['displaced']['access'] == 'excluded'


@pytest.mark.parametrize('case', wells.CASES)
def test_displayed_axial_intervals_and_owners_match_the_public_markers(case):
    from devtools.benchlab.plot_well_anchor_ownership import upper_rows

    rows = upper_rows(case)
    cuts = study.receipt(case)['cuts'][-4:]
    for (r, interval, fid, volume), cut in zip(rows, cuts, strict=True):
        assert r == 10 * F(cut['probe_nm'])
        assert (interval is None) == (fid is None) == (volume == 0)
        for name in ('displaced', 'upper'):
            z = 10 * float(ref.ANCHORS[name][2])
            fits = interval is not None and interval[0] < z < interval[1]
            anchor = cut['anchors'][name]
            assert fits == (anchor['fit'] == 'free')
            if fits:
                assert anchor['parent_id'] == fid
