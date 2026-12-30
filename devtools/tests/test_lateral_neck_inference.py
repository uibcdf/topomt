from fractions import Fraction as F

from devtools.benchlab import lateral_neck_inference as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.surface_pass import CASE as BYPASS_CASE

RECEIPTS = {
    12: '89b8b0a2969e638ba65246b1286605f256dca788d16f897ca01d3c9588fd23e8',
    14: 'ea472b96ee4dfc6151c0282fcb8a83e6188c1669676b0368a81f22405e0b6ae9',
    16: '9ff3f7e206a08544089fdb6da9ba65f59f063bc30774f04216847a73950e2d78',
    'bypass': '2eae50222d92207927ab160976db928dff161fce30ff90c4e084e5a1154ac2c3',
}


def test_projected_atom_layers_and_midpoints_are_ordered():
    centers = [(F(0), F(y), F(0)) for y in (-2, 1, 1, 3, 6)]
    levels = study.sample_offsets(centers, (F(0), F(1), F(0)), (F(0),) * 3, F(5))
    assert levels == [F(1, 2), F(1), F(2), F(3), F(4)]


def test_bypass_and_two_exposed_halves_do_not_define_a_pocket_extent():
    parts = {0: {'opening_ids': [1]}, 1: {'opening_ids': [1]}}
    portals = {0: {'part_ids': [0, 1]}, 1: {'part_ids': [0, 1]}}
    assert study.cut_groups(parts, portals, [0]) == [
        {'part_ids': [0, 1], 'opening_ids': [1]},
    ]
    assert study.cut_groups(parts, portals, [0, 1]) == [
        {'part_ids': [0], 'opening_ids': [1]},
        {'part_ids': [1], 'opening_ids': [1]},
    ]


def _lateral(ticks: int) -> dict:
    return _read(
        study.prior.lateral.CASE / f'lateral_{ticks}_inferred_neck_v1.json.gz',
        RECEIPTS[ticks],
    )


def test_both_open_probes_infer_the_verified_neck():
    areas = []
    for ticks in (12, 14):
        row = _lateral(ticks)
        prediction, outcome = row['prediction'], row['evidence']
        assert prediction['normal'] == ['0', '1', '0']
        assert len(prediction['offsets_nm']) == 9
        assert len(prediction['selected']) == 1
        assert outcome['section']['offset_nm'] == '1/2'
        assert all(
            outcome[k]
            for k in (
                'same_reference_plane',
                'matches_reference_area',
                'matches_reference_distal_volume',
                'matches_total_volume',
                'recess_witness_retained',
                'whole_prism_retained',
            )
        )
        assert outcome['original_openings'] == [1]
        assert outcome['distal_openings'] == []
        areas.append(tuple(map(F, outcome['area_nm2'])))
    assert 0 < areas[1][0] <= areas[1][1] < areas[0][0]


def test_contact_preserves_the_void_and_exposes_the_other_cut():
    row = _lateral(16)
    outcome = row['evidence']
    assert outcome['recess_type'] == 'void'
    assert outcome['recess_access'] == 'enclosed'
    assert outcome['neck'] == 'unavailable'
    remaining = outcome['residual_cut']
    plane = remaining['section']
    assert F(plane['offset_nm']) / plane['normal'][1] == F(5, 16)
    assert not remaining['recess_witness_retained']
    assert not remaining['matches_reference_distal_volume']
    assert remaining['matches_total_volume']
    assert remaining['original_openings'] == [1]
    assert 0 < F(remaining['distal_volume_nm3'][1]) < F(1, 1000)


def test_low_cuts_leave_the_upper_route_and_full_cut_preserves_exits():
    row = _read(BYPASS_CASE / 'neck_rejection_v1.json.gz', RECEIPTS['bypass'])
    assert F(row['upper_path']['crossing_nm'][2]) > F(row['cap_nm'])
    assert F(row['upper_path']['capacity_nm'][0]) > F(row['probe_nm'])
    trials = row['trials']
    for name in ('first_low', 'second_low', 'both_low'):
        assert len(trials[name]['pieces']) == 1
    assert (
        sorted(trials['first_low']['blocked'] + trials['second_low']['blocked'])
        == trials['both_low']['blocked']
    )
    entire = trials['entire_divider']
    (upper,) = set(entire['blocked']) - set(trials['both_low']['blocked'])
    plane = row['planes'][row['portals'][str(upper)]['plane_id']]
    assert plane['normal'] == [1, 0, 0]
    assert [g['opening_ids'] for g in entire['pieces']] == [[1], [1]]
