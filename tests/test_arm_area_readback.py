"""Keep signed area differences distinct from Chamber ownership."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import arm_area_readback as study
from devtools.benchlab import arm_area_reference as ref
from devtools.benchlab import motif_qualification as capture
from devtools.benchlab import staggered_window as arms
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.rectangular_registration import checked_bounds
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize(
    'middle, final, label, reverse',
    [
        ((4, 5), (1, 3), 'decreasing', 'increasing'),
        ((8, 9), (4, 5), 'maximum', 'maximum'),
        ((4, 5), (8, 9), 'minimum', 'minimum'),
        ((4, 6), (1, 2), 'unresolved', 'unresolved'),
        ((4, 5), (3, 8), 'unresolved', 'unresolved'),
        ((6, 7), (6, 7), 'unresolved', 'unresolved'),
    ],
)
def test_two_signed_intervals_are_retained_even_for_ties(middle, final, label, reverse):
    profile = [(6, 7), middle, final]
    result = study.change(profile)
    assert result['label'] == label
    assert result['delta_nm2'] == [
        [str(middle[0] - 7), str(middle[1] - 6)],
        [str(final[0] - middle[1]), str(final[1] - middle[0])],
    ]
    assert study.change(profile[::-1])['label'] == reverse


def test_no_skipping_a_station_or_using_an_invalid_area_interval():
    for values in ([], [(1, 2)] * 2, [(3, 2)] * 3, [(0, 1)] * 3):
        with pytest.raises(ValueError):
            study.change(values)


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_selected_window_separates_the_same_outlet_for_either_normal(backend):
    name = 'contracting'
    model = arms.arms()[0][name]
    topo, raw, (parent,), _ = capture._capture(model, backend)
    before = capture._state(topo, raw), topo.to_records()
    area = ref.section(model, arms.CENTER)['area_nm2']
    observed = study.station(topo, parent, arms.CENTER, 4, area)
    assert observed['outlets'] == [[1, 2, 3], [4]]
    assert float(F(observed['area_nm2'][0])) * 100 == pytest.approx(0.47519421)
    assert before == (capture._state(topo, raw), topo.to_records())


def test_chart_keeps_the_two_scales_and_the_distal_split():
    import numpy as np

    from devtools.benchlab.plot_arm_area import draw

    local, wide = draw().axes
    assert np.asarray(local.lines[0].get_xdata(), dtype=float).tolist() == [
        12.5 + k * 0.15625 for k in range(-4, 5)
    ]
    shared, lower, upper = (
        np.asarray(line.get_xydata(), dtype=float) for line in wide.lines
    )
    assert shared[:, 0].tolist() == [10, 12.5]
    assert lower[0, 0] == upper[0, 0] == 15
    assert lower[0, 1] < shared[1, 1] < upper[0, 1]


def test_both_panels_retain_four_extents_and_separate_local_from_longer_range_change():
    data = _read(
        ref.CASE / 'arm_area_readback_v1.json.gz',
        'e441b3348aecee96b301ea1c69262769858b148eeb9df8ae479b2c9e59cf8d2e',
    )
    assert data['reference_sha256'] == study.REFERENCE
    assert data['predictions_sha256'] == arms.PREDICTION_SHA
    reference = _read(ref.CASE / 'arm_area_reference_v1.json.gz', study.REFERENCE)
    assert data['direction_nm'] == reference['direction_nm']
    assert data['normals'] == [[1, 0, 0], [-1, 0, 0]]
    assert data['cases'].keys() == {'contracting', 'reopening'}
    for name, case in data['cases'].items():
        model = reference['cases'][name]
        assert case['probe_nm'] == model['probe_nm'] == '3/32'
        assert case['source_sha256'] == model['source_sha256']
        assert case['extents_sha256'] == arms.CHECKS[name]
        saved = _read(
            ref.CASE / f'staggered_window_{name}_v1.json.gz', arms.CHECKS[name]
        )
        python, rust = (case['results'][k] for k in ('python', 'rust'))
        for field in ('graph', 'stations', 'changes', 'search_offsets'):
            assert python[field] == rust[field]
        assert [r['public_chamber'] for r in (python, rust)] == saved['public_chamber']
        assert python['public_chamber']['extent_status'] == 'multiple_extents'
        assert len(python['public_chamber']['cut_intervals_nm3']) == 4
        assert python['stations'].keys() == model['stations'].keys()
        for x, reading in python['stations'].items():
            assert reading['outlets'] == [[1, 2, 3], [4]]
            checked_bounds(reading['area_nm2'], model['stations'][x]['area_nm2'], 12)
        changes = study.profile(python['stations'])
        assert changes == python['changes']
        assert [r['forward']['label'] for r in changes[:-1]] == [
            'minimum',
            'minimum',
            'decreasing',
            'decreasing',
            'minimum',
            'minimum',
            'increasing',
            'increasing',
        ]
        directed = name == 'contracting'
        assert changes[-1]['forward']['label'] == (
            'decreasing' if directed else 'minimum'
        )
        assert changes[-1]['reverse']['label'] == (
            'increasing' if directed else 'minimum'
        )
        assert python['search_offsets'] == {
            offset: dict(
                window_indices=[3, 4, 5],
                contraction='supported' if directed else 'excluded',
            )
            for offset in ('0', '1/2', '1/3')
        }
