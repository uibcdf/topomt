"""Hold the topology, volumes and incidences of the five-ring control fixed."""

from fractions import Fraction as F

from devtools.benchlab import axial_chain_reference as study


def test_two_interior_rooms_keep_both_joins_and_disjoint_volumes():
    report = study.reference()
    assert report == study.frozen()
    assert [r['rooms'] for r in report['sweep']] == [
        [dict(cores=['a', 'b', 'c', 'd'], outlets=['west', 'east'])],
        [
            dict(cores=['a', 'b'], outlets=['west']),
            dict(cores=['c'], outlets=[]),
            dict(cores=['d'], outlets=['east']),
        ],
        [
            dict(cores=['a'], outlets=['west']),
            dict(cores=['b'], outlets=[]),
            dict(cores=['c'], outlets=[]),
            dict(cores=['d'], outlets=['east']),
        ],
    ]
    assert len(report['parts']) == 4
    for part in report['parts']:
        assert (part['regions'], part['openings']) == (1, 2)
        start, end = (part['locations'][n] for n in ('start', 'end'))
        assert start['free'] and end['free'] and start['region'] == end['region']
        assert start['opening'] != end['opening']
        a, b = map(F, part['volume_nm3'])
        assert a > 0 and 0 <= b - a <= F(1, 10**9)
    assert [F(p['closure_nm']) / study.UNIT for p in report['portals']] == [41, 40, 40]
    for row in report['portals']:
        a, b = map(F, row['area_nm2'])
        assert a > 0 and 0 <= b - a <= F(1, 10**9)
