import json
from fractions import Fraction as F

from devtools.benchlab import whole_region_limit
from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.four_window_chamber_reference import CASE
from devtools.benchlab.whole_region_limit import PROTOCOL, REFERENCE, _minimum_selection
from topomt.tools.features import FeatureExtentReference


def test_south_offset_uses_the_frozen_open_cut_and_reference(monkeypatch):
    def measure(source, prediction, cut, saved, *, methods, record_hops):
        assert source.probe == F(3, 32)
        assert source.digest == cut['hull']['model_sha256']
        assert source.digest == prediction['cuts'][0]['model_sha256']
        assert methods == ('relative_or_tied',)
        assert record_hops
        assert (
            prediction['supports']['nearer']
            == prediction['supports']['relative_or_tied']
        )
        assert F(saved['relative_or_tied']['missed'][0]) > 0
        return {'status': 'unresolved_split_carriers'}

    monkeypatch.setattr(whole_region_limit, '_case_limit', measure)
    study = whole_region_limit.evaluate_south_offset()
    assert study['probe_nm'] == 0.09375
    assert study['result']['status'] == 'unresolved_split_carriers'


def test_saved_south_offset_separates_strict_hop_loss_from_boundary_resolution():
    study = _read(
        'south_offset_region_limit_v1.json',
        '7476f9116215164ef10247d863a5ac3218cbbe8a2ae7a74684facdbdadcd8978',
    )
    assert study['protocol_sha256'] == whole_region_limit.SOUTH_PROTOCOL
    assert study['reference_sha256'] == whole_region_limit.HELD_REFERENCE
    assert study['predictions_sha256'] == whole_region_limit.GEOMETRIC_PREDICTIONS
    result = study['result']
    assert result['status'] == 'minimum_attained'
    assert result['connected_groups'] == [result['selected_regions']]
    assert len(result['selected_regions']) == 22
    assert not result['unresolved_regions']
    assert result['minimum_error_nm3'] == result['selection']['symmetric_difference']
    assert 0 < F(result['minimum_error_nm3'][0])
    baseline = result['policies']['relative_or_tied']
    assert baseline['regions_added'] == [8]
    assert not baseline['regions_removed']
    assert result['regions']['8']['location'] == 'central'
    assert result['regions']['8']['outside_nm3'] == ['0', '0']
    assert result['hop_distances']['8'] == {'chamber': 2, 'competitors': 1}
    mixed = {i for i, row in result['regions'].items() if row['location'] == 'mixed'}
    assert mixed == {'7', '20'}
    assert 7 not in result['selected_regions'] and 20 in result['selected_regions']
    assert result['selection']['missed'] == result['regions']['7']['inside_nm3']
    assert result['selection']['excess'] == result['regions']['20']['outside_nm3']


def test_whole_region_minimum_prefers_the_smaller_spatial_error():
    parts = {1: ((F(4), F(4)), (F(1), F(1))), 2: ((F(2), F(2)), (F(3), F(3)))}
    selected, unresolved = _minimum_selection(parts)
    ref = FeatureExtentReference(
        parts, unit='nm**3', support_key='regions', reference_key='box'
    )
    score = ref.compare(selected, support_key='regions')
    assert (selected, unresolved) == ([1], [])
    assert score['missed'] == (2, 2)
    assert score['excess'] == (1, 1)
    assert score['symmetric_difference'] == score['minimum_union_error'] == (3, 3)


def test_overlapping_bounds_withhold_the_best_choice_but_keep_a_candidate():
    parts = {4: ((F(1), F(3)), (F(2), F(4))), 6: ((F(1), F(1)), (F(1), F(1)))}
    selected, unresolved = _minimum_selection(parts)
    assert (selected, unresolved) == ([], [4])


def test_saved_offset_limit_needs_both_better_voting_and_subregion_support():
    result = json.loads((CASE / 'whole_region_limit_v1.json').read_bytes())
    assert result['protocol_sha256'] == PROTOCOL
    assert result['reference_sha256'] == REFERENCE
    straight, offset = (result['states'][s] for s in ('straight', 'offset'))
    assert straight['minimum_error_nm3'] == ['0', '0']
    assert straight['policies']['relative_or_tied']['symmetric_difference'] == [
        '0',
        '0',
    ]
    assert offset['status'] == 'minimum_attained'
    assert [len(group) for group in offset['connected_groups']] == [18]
    assert offset['minimum_error_nm3'] == offset['selection']['symmetric_difference']
    assert F(offset['minimum_error_nm3'][0]) > 0
    assert offset['policies']['relative']['regions_added'] == [4]
    assert not offset['policies']['relative']['regions_removed']
    mixed = {i: r for i, r in offset['regions'].items() if r['location'] == 'mixed'}
    assert set(mixed) == {'3', '59'}
    assert '3' not in {str(i) for i in offset['selected_regions']}
    assert 59 in offset['selected_regions']
    assert mixed['3']['possible_exterior_planes'] == ['y-']
    assert mixed['59']['possible_exterior_planes'] == ['y+']
    assert len(offset['measured_contained_splits']) == 2
    for split in offset['measured_contained_splits'].values():
        assert split['regions'] == 2
        assert all(
            offset['regions'][i]['outside_nm3'] == ['0', '0']
            for i in split['locations']
        )
