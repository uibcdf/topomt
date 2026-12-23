"""Guard the prospective use of signed connected-volume contrasts."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab.window_scales import (
    CALIBRATION,
    PROTOCOL,
    PROTOCOL_PATH,
    contrast_status,
    holdouts,
    persistent_status,
)


def test_exact_local_symmetry_excludes_a_station_with_overlapping_bounds():
    unresolved = (F(-1, 1000), F(1, 1000))
    assert contrast_status(unresolved, same_model=False) == 'unresolved'
    assert contrast_status(unresolved, same_model=True) == 'nonpositive'
    assert contrast_status((F(1), F(2)), same_model=False) == 'positive'
    assert contrast_status((F(-2), F(-1)), same_model=False) == 'nonpositive'


def test_persistence_requires_both_longer_scales_and_preserves_censoring():
    assert persistent_status('supported', ('positive', 'positive')) == 'supported'
    assert persistent_status('supported', ('positive', 'censored')) == 'unresolved'
    assert persistent_status('unresolved', ('positive', 'positive')) == 'unresolved'
    assert persistent_status('supported', ('positive', 'nonpositive')) == 'excluded'
    assert persistent_status('excluded', ('positive', 'positive')) == 'excluded'


def test_frozen_holdouts_distinguish_exact_symmetry_from_a_remaining_area_tie():
    payload = (
        PROTOCOL_PATH.parent / 'window_scales_predictions_v1.json.gz'
    ).read_bytes()
    assert sha256(payload).hexdigest() == (
        'acaf4cef237b6571a7ee67c2ab29300c1a65a15ed15af7e627debbe24c5bbfa5'
    )
    data = json.loads(gzip.decompress(payload))
    assert data['protocol_sha256'] == PROTOCOL
    assert data['calibration_sha256'] == CALIBRATION
    models, _ = holdouts()
    for name, case in data['cases'].items():
        assert case['source_sha256'] == models[name].digest
        assert case['area_rank']['status'] == 'ambiguous'
        rows = {row['position_nm']: row for row in case['stations']}
        interior, window = rows['1/2'], rows['1']
        assert interior['area_nm2'] == window['area_nm2']
        assert interior['status'] == window['status'] == 'supported'
        throat = rows['5/4']
        assert throat['scales'][1]['same_model'] and throat['status'] == 'excluded'
        if name == 'repeated_window':
            assert rows['2']['area_nm2'] == window['area_nm2']
            assert rows['2']['status'] == 'supported'


@pytest.mark.parametrize(
    ('case', 'sha', 'meets_criterion', 'competitor'),
    [
        (
            'single_window',
            '4742eae04b1cc39109e327df8e7af2021302e92d208b303638a1aef50a19249b',
            False,
            F(5, 4),
        ),
        (
            'repeated_window',
            'ec84b4d529f67848ffbb2cdce8b8756094a65b750a546a9be68f3f621081b1b6',
            True,
            F(2),
        ),
    ],
)
def test_frozen_spatial_checks_preserve_the_mouths_and_measure_the_tied_extent(
    case, sha, meets_criterion, competitor
):
    payload = (PROTOCOL_PATH.parent / f'window_scales_{case}_v1.json.gz').read_bytes()
    assert sha256(payload).hexdigest() == sha
    data = json.loads(gzip.decompress(payload))
    frozen = (
        PROTOCOL_PATH.parent / 'window_scales_predictions_v1.json.gz'
    ).read_bytes()
    assert data['prediction_sha256'] == sha256(frozen).hexdigest()
    assert data['backends'] == ['python', 'rust']
    assert data['same_near_box']['certified']
    assert data['meets_case_criterion'] is meets_criterion
    cuts = {F(row['east_plane_nm']): row for row in data['candidates']}
    assert set(cuts) == {F(1, 2), F(1), competitor}
    for row in cuts.values():
        assert row['checked_topology']['surviving_components'] == 5
        assert sorted(part[0] for part in row['part_openings'] if part) == [1, 2, 3, 4]
    assert F(cuts[F(1, 2)]['missed_nm3'][0]) > F(9, 1000)
    assert cuts[F(1)]['missed_nm3'] == cuts[F(1)]['excess_nm3'] == ['0', '0']
    assert F(cuts[competitor]['excess_nm3'][0]) > F(1, 1000)
