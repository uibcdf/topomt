import json
from fractions import Fraction as F

from devtools.benchlab.four_window_chamber_reference import CASE
from devtools.benchlab.whole_region_limit import PROTOCOL, REFERENCE, _minimum_selection
from topomt.tools.features import FeatureExtentReference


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
