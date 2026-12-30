from fractions import Fraction as F

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.recess_radius_lineage import select_witnesses
from devtools.benchlab.terminal_reference import CASE

RECEIPTS = {
    'lateral': '0fd1e9199d7fa83b4c1799687185fbec8f968c6b49583bd52d75b36bc10d5966',
    'paired': '3573131d9fc48e81b893fd84d5caaeaff35043f9cdcf5c5cc4d8dfa0b057a5ad',
}


def test_select_witnesses_prefers_clearance_then_spatial_separation():
    positions = {(F(x), F(0), F(0)): F(m) for x, m in [(0, 8), (1, 7), (2, 4), (4, 3)]}
    assert [p[0] for p in select_witnesses(positions, limit=2)] == [0, 2]
    assert [p[0] for p in select_witnesses(positions, limit=5)] == [0, 2, 1]


def test_select_witnesses_requires_a_positive_margin_and_keeps_ties_stable():
    positions = {(F(x), F(0), F(0)): F(m) for x, m in [(2, 3), (-2, 3), (0, 0)]}
    assert [p[0] for p in select_witnesses(positions, limit=2)] == [-2, 2]
    assert select_witnesses({(F(0),) * 3: F(0)}) == []


def _observations(case: str) -> dict:
    return _read(CASE / f'{case}_radius_lineage_v1.json.gz', RECEIPTS[case])


def test_lateral_void_continues_the_inferred_recess_and_stays_distinct_from_the_residual_cut():
    result = _observations('lateral')
    before, during, contact = result['levels']
    labels = result['anchor_sets']['recess']
    assert len(labels) == 2
    for level in (before, during):
        assert level['geometry']['rooms']['recess']['opening_ids'] == []
        assert all(level['witnesses'][name]['access'] == 'open' for name in labels)
    enclosed = contact['geometry']['recess']
    assert enclosed['surviving'] == labels
    assert enclosed['fit_at_neck'] == 'contact'
    assert enclosed['free_planar_patches'] == 0
    assert F(enclosed['volume_nm3'][1]) < F(
        during['geometry']['rooms']['recess']['volume_nm3'][0]
    )
    assert {contact['witnesses'][name]['feature_id'] for name in labels} == {
        enclosed['feature_id']
    }
    assert (
        result['residual_cut']['owner']
        == contact['witnesses']['course']['feature_id']
        == 'POC-1'
    )
    assert enclosed['feature_id'] == 'VOI-1'


def test_paired_recesses_keep_two_descendants_under_one_original_mouth():
    result = _observations('paired')
    contact = result['levels'][-1]
    rooms = contact['geometry']
    left, right = rooms['left_recess'], rooms['right_recess']
    assert left['volume_nm3'] == right['volume_nm3']
    assert {left['feature_id'], right['feature_id']} == {'VOI-1', 'VOI-2'}
    assert contact['witnesses']['course']['opening_ids'] == [1]
    for name, support in rooms.items():
        assert support['surviving'] == result['anchor_sets'][name]
        assert support['free_planar_patches'] == 0
        assert support['opening_ids'] == []
        assert all(
            contact['witnesses'][k]['feature_id'] == support['feature_id']
            for k in support['surviving']
        )
    events = result['native_intervals'][-1]
    assert events['regions']['joins'] == [{'smaller_id': 1, 'larger_ids': [1, 2, 3]}]
    assert len(events['openings']['links']) == 1
    assert result['public_sweep']['largest_open_nm'] == '7/64'
    assert result['public_sweep']['smallest_enclosed_nm'] == '1/8'
