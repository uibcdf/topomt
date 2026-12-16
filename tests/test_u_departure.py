"""A physical exit must survive an actual restriction to the transverse slab."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import u_departure_reference as ref
from devtools.benchlab import u_departure_study as study
from devtools.benchlab import u_section_reference as base
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.bend_section_reference import CellSections
from devtools.benchlab.slab_exits import SlabExits
from devtools.benchlab.slab_reference import verify
from devtools.reference_validator.model import Box, Model, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate


def test_geometry_distinguishes_attainment_from_approach():
    rows = ref.predict(base.model('window'))
    assert (
        record_digest(rows)
        == '8eebf58fe0e2de8f3bcf1b54766ef8e3fece6cf49dc51a765fbc506edba5aae1'
    )
    assert len(rows) == 8
    for key, row in rows.items():
        assert set(row) == {'left', 'right', 'side'}
        for mouth, r in row.items():
            lo, hi = map(F, r['distance_nm'])
            assert 0 <= lo <= hi < lo + F(1, 10**20)
            assert hi <= F(r['witness_distance_upper_nm']) < lo + F(1, 10**9)
            if mouth != 'side':
                assert r['attained'] == key.endswith('horizontal')
            else:
                assert r['attained'] == (hi == 0)
    for key, value in (
        ('left/5.5/horizontal', 0.416916),
        ('right/5.5/horizontal', 0.416916),
        ('left/7.5/horizontal', 1.416916),
        ('right/7.5/horizontal', 0),
        ('left/5.5/low', 0),
    ):
        assert 10 * float(F(rows[key]['side']['distance_nm'][0])) == pytest.approx(
            value, abs=1e-6
        )
    assert F(rows['left/5.5/high']['side']['distance_nm'][0]) > 0
    with pytest.raises(ValueError):
        ref.predict(base.model('original'))


def test_artificial_caps_do_not_add_openings_and_distances_ignore_normal_scale():
    box = Box(point([-2, -2, -1]), point([2, 2, 1]))
    model = Model.from_spheres(
        [(x, y, 0) for x in (-1, 1) for y in (-1, 1)], [F(1, 2)] * 4, 0, domain=box
    )

    def opening(p):
        assert any(
            x == lo or x == hi
            for x, lo, hi in zip(p, box.lower, box.upper, strict=True)
        )
        return 1

    scan = SlabExits(model, opening)
    stations = {'p': point([0, 0, 0])}
    a = scan.cut(stations, (0, 0, 1), F(1, 4))
    assert a == scan.cut(stations, (0, 0, -7), F(7, 4))
    assert a['reachable'] == {'p': [1]} and len(a['parts']) == 1
    assert a['artificial'] > 0
    checked = CellSections(model, topology_certificate(model))
    verify(checked, stations, (0, 0, 1), F(1, 4), a, {1: 'PATCH-1'})
    with pytest.raises(ValueError, match='opening'):
        verify(checked, stations, (0, 0, 1), F(1, 4), a, {1: 'fake'})
    with pytest.raises(ValueError):
        scan.cut(stations, (0, 0, 0), F(1))
    with pytest.raises(ValueError):
        scan.cut(stations, (0, 0, 1), F(-1))


def test_strict_contact_can_block_zero_without_blocking_any_positive_width():
    box = Box(point([-1] * 3), point([1] * 3))
    model = Model.from_spheres([(0, 0, 0)], [1], 0, domain=box)
    scan = SlabExits(model, lambda p: 1)
    stations = {'a': point([F(4, 5), F(4, 5), 0]), 'b': point([-F(4, 5), F(4, 5), 0])}
    assert len(scan.cut(stations, (0, 0, 1), F(0))['parts']) == 4
    assert len(scan.cut(stations, (0, 0, 1), F(1, 2**36))['parts']) == 1
    checker = CellSections(model, topology_certificate(model))
    for w in (F(0), F(1, 2**36)):
        verify(
            checker,
            stations,
            (0, 0, 1),
            w,
            scan.cut(stations, (0, 0, 1), w),
            {1: 'PATCH-1'},
        )


def test_search_preserves_zero_and_positive_sides_of_transitions():
    def reached(width):
        return [1] + ([2] if width > F(1, 3) else []) + ([3] if width >= F(1) else [])

    bounds = study.search(reached, [1, 2, 3], F(1))
    assert bounds[1] == (0, 0)
    assert bounds[2][0] <= F(1, 3) < bounds[2][1]
    assert bounds[3][0] < 1 == bounds[3][1]
    assert max(b - a for a, b in bounds.values()) <= F(1, 10**9)
    with pytest.raises(ValueError):
        study.search(reached, [4], F(1))


def test_recorded_slab_brackets_keep_physical_destinations_and_precision():
    evidence = base.ROOT / 'devguide/evidence'
    parent = _read(evidence / 'dfnd_u_tilt_v1.json.gz', ref.PARENT)
    data = _read(
        evidence / 'dfnd_u_departure_v1.json.gz',
        '2d3953df80fab76bca1218873ed89d4739b150a5baac7a452bde36e22af86255',
    )
    assert data['schema'] == 'topomt.benchlab.u-departure/1'
    assert (
        data['protocol_sha256'] == ref.PROTOCOL and data['parent_sha256'] == ref.PARENT
    )
    for key in ('owner', 'labels', 'model_sha256', 'topology_sha256'):
        assert data[key] == parent[key]
    assert set(data['scientific_attribution']) == {'python', 'rust'}
    assert data['reference'] == ref.predict(base.model('window'))
    assert sum(len(r['checked']) for r in data['planes']) == 27
    assert {key for r in data['planes'] for key in r['results']} == set(ref.stations())
    for plane in data['planes']:
        for key, row in plane['results'].items():
            assert set(row) == set(data['labels'])
            for name, trial in row.items():
                oid = data['labels'][name]
                lower, upper = trial['offsets']
                assert oid in plane['checked'][upper]['reachable'][key]
                if upper != '0':
                    assert oid not in plane['checked'][lower]['reachable'][key]
                a, b = map(F, trial['distance_nm'])
                lo, hi = map(F, data['reference'][key][name]['distance_nm'])
                assert a <= lo <= hi <= b <= a + F(1, 10**9)
