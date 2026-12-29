"""Test the axial prediction separately from the DFND owner of each point."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import well_anchor_reference as reference
from devtools.benchlab import well_collar as wells
from devtools.benchlab import well_volume_partition as balance
from devtools.benchlab.asymmetric_chamber import _read


@pytest.mark.parametrize('case', wells.CASES)
def test_limit_orders_and_exact_layer_contacts(case):
    probes = reference.PROBES
    assert len(probes) == 8
    assert set(probes) == set(wells.PROBES) | set(balance.PROBES) | {F(9, 64)}
    lo, hi = reference.upper_limit(case)
    assert 0 < hi - lo <= F(1, 2**90)
    assert reference.upper_survives(case, lo)
    assert not reference.upper_survives(case, hi)
    if case == 'uniform':
        assert (lo, hi) == wells._fit_interval(wells.ANCHORS['interlayer'])
        assert balance.LATER < lo < hi < wells.FULL
    else:
        assert reference.EXTRA < lo < hi < balance.LATER
    assert reference.inventory(case, wells.COLLAR_CONTACT) == (
        1,
        int(case == 'uniform'),
    )
    assert reference.inventory(case, wells.BARE_CONTACT) == (2, 0)
    assert reference.inventory(case, balance.LATER) == (1 + int(case == 'uniform'), 0)


@pytest.mark.parametrize('case', wells.CASES)
def test_upper_midpoint_and_displaced_point_across_the_split(case):
    model = wells.fixture(case)

    def state(name, r):
        return wells.anchor_reference(
            replace(model, probe=r), case, reference.ANCHORS[name]
        )['fit']

    assert state('lower', wells.BARE_CONTACT) == 'contact'
    assert state('upper', wells.INTERLAYER) == 'free'
    assert state('upper', reference.EXTRA) == (
        'overlap' if case == 'collar' else 'free'
    )
    assert state('displaced', reference.EXTRA) == 'free'
    assert state('interlayer', balance.LATER) == 'free'
    assert state('upper', balance.LATER) == ('overlap' if case == 'collar' else 'free')
    assert state('displaced', balance.LATER) == 'overlap'


def test_reference_requires_the_whole_split_and_correct_opening_count():
    for regions, openings in ((1, 0), (2, 1)):
        with pytest.raises(ArithmeticError, match='inventory'):
            reference.check_cut(
                'collar', reference.EXTRA, dict(regions=regions, openings=openings)
            )


def test_upper_limit_rejects_a_different_top_sheet():
    with pytest.raises(ValueError, match='well'):
        reference.upper_limit('unknown')


@pytest.mark.parametrize('case', wells.CASES)
def test_supplement_retains_positive_bounded_volumes_for_both_siblings(case):
    data = _read(
        wells.CASE / f'{case}_anchor_reference_v1.json.gz', reference.DIGESTS[case]
    )
    assert data['protocol_sha256'] == reference.PROTOCOL
    assert tuple(map(F, data['upper_limit_nm'])) == reference.upper_limit(case)
    assert set(data['reference']) == set(map(str, reference.SUPPLEMENT))
    for r, row in data['reference'].items():
        reference.check_cut(case, F(r), row)
        assert {c['id'] for c in row['components']} == set(row['incidence'])
        for item in (row, *row['components']):
            lo, hi = map(F, item['volume_nm3'])
            assert 0 < lo <= hi <= lo + F(1, 10**9)
    extra = data['reference'][str(reference.EXTRA)]
    assert extra['locations']['upper']['free'] == (case == 'uniform')
    assert (
        extra['locations']['displaced']['region']
        != extra['locations']['interlayer']['region']
    )
    extra['locations']['displaced']['region'] = extra['locations']['interlayer'][
        'region'
    ]
    with pytest.raises(ArithmeticError):
        reference.check_cut(case, reference.EXTRA, extra)
