from fractions import Fraction as F

import pytest

from devtools.benchlab import curved_throat_study as bend


def test_minima_keep_compatibly_tied_intervals():
    rows = [
        {'area_nm2': ['1', '2']},
        {'area_nm2': ['2', '3']},
        {'area_nm2': ['3', '4']},
    ]
    assert bend.possible_minima(rows) == rows[:2]
    with pytest.raises(ValueError, match='positive area'):
        bend.possible_minima([{'area_nm2': ['1', '0']}])


def test_coarse_bend_proposes_the_same_new_stations_for_both_scales():
    rows = bend.coarse()
    estimates = bend.by_span(rows)
    assert set(estimates) == {F(1, 16), F(1, 8)}
    assert [F(bend.possible_minima(r)[0]['fraction']) for r in estimates.values()] == [
        F(1, 4),
        F(3, 8),
    ]
    assert bend.refinement(rows) == [7, 9, 11, 13]


def test_registered_refinement_separates_area_from_route_clearance():
    data = bend._read(
        bend.CASE / 'throat_refinement_v1.json.gz',
        '2f5935bec6d1700c49c975f2ad33c11ee90ed5245025cd4eb4dc58eebc06c618',
    )
    assert data['common_stations'] == ['11/32']
    assert len(data['checked']) == 8
    assert all(not row['reachable'] for row in data['checked'])
    for rows in data['area_minima'].values():
        (area_minimum,) = rows
        (clearance_minimum,) = data['clearance']['limits']
        assert F(area_minimum['arc_nm'][1]) < F(clearance_minimum['arc_nm'][0])
