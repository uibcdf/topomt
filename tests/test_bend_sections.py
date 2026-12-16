"""Compare two transverse constructions on a curved route with a separate pocket."""

from collections import Counter
from fractions import Fraction as F

import pytest

from devtools.benchlab import bend_section_reference as reference
from devtools.benchlab import bend_section_study as study
from devtools.benchlab.transverse_exits import section
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate


def _source():
    box = Box(point([-1] * 3), point([1] * 3))
    return Model.from_spheres([(0, 0, 0)], [1], 0, domain=box)


def test_certified_slices_can_split_one_volume_into_four_pieces():
    model = _source()
    solver = reference.CellSections(model, topology_certificate(model))
    stations = [point([x, y, 0]) for x in (-1, 1) for y in (-1, 1)]
    cut = solver.cut(point([0, 0, 0]), (0, 0, 1))
    assert len(cut.parts) == 4
    assert {part['region'] for part in cut.parts} == {'REG-1'}
    assert [part['openings'] for part in cut.parts] == [['PATCH-1']] * 4
    assert len({cut.locate(p) for p in stations}) == 4
    for p in (point([0, 0, 0]), point([0, 1, 0]), point([1, 1, 1]), point([2, 0, 0])):
        with pytest.raises(ValueError):
            cut.locate(p)
    above = solver.cut(point([0, 0, F(1, 2**24)]), (0, 0, 1))
    assert len(above.parts) == 1
    with pytest.raises(ValueError):
        solver.cut(stations[0], (0, 0, 0))


def test_coincident_bisector_does_not_duplicate_a_patch():
    box = Box(point([-1] * 3), point([1] * 3))
    model = Model.from_spheres([(0, 0, -0.5), (0, 0, 0.5)], [0.75, 0.75], 0, domain=box)
    solver = reference.CellSections(model, topology_certificate(model))
    p = point([0.75, 0, 0])
    cut = solver.cut(p, (0, 0, -1))
    assert len(cut.parts) == 1 and cut.locate(p) == 0
    assert cut.parts[0]['openings'] == ['PATCH-1']
    assert cut.parts == solver.cut(p, (0, 0, 1)).parts


def test_certification_rejects_an_unchecked_vertex():
    model = _source()
    proof = topology_certificate(model)
    proof['cells'][0]['vertices'].pop()
    with pytest.raises(ValueError):
        reference.CellSections(model, proof)


def test_fixed_positions_and_secant_scales():
    model, route, planes = study.inputs()
    assert model.digest == route['model_sha256']
    assert len(planes) == 34
    for short, long in zip(planes[::2], planes[1::2], strict=True):
        assert short['half_span'] == '1/16' and long['half_span'] == '1/8'
        assert short['position_nm'] == long['position_nm']
        assert short['arc_nm'] == long['arc_nm']
        assert short['normal'] != long['normal']
    assert sum(p['archive'] is not None for p in planes) == 30
    assert [planes[i]['fraction'] for i in (0, 16, -1)] == ['1/256', '1/2', '255/256']


def test_cross_check_detects_a_wrong_assignment_even_on_one_3d_region():
    model = _source()
    station = point([0.75, 0.75, 0])
    normal = (0, 0, 1)
    check = reference.CellSections(model, topology_certificate(model)).cut(
        station, normal
    )
    raw = section(model, {'route': station}, normal)
    owners = ['REG-1'] * 4
    for w in raw['boundary']:
        w['opening'] = 1
    study.match(raw, station, check, owners, {1: 'PATCH-1'})
    raw['stations']['route'] = 0
    with pytest.raises(ValueError, match='station'):
        study.match(raw, station, check, owners, {1: 'PATCH-1'})
    raw['stations']['route'] = 3
    with pytest.raises(ValueError, match='opening'):
        study.match(raw, station, check, owners, {1: 'wrong'})


def test_recorded_owners_and_endpoints():
    saved = study._read(
        study.PLAN.parents[1] / 'evidence/dfnd_bend_sections_v1.json.gz',
        '4f1b2fe7685980f45c1ff69d360422c1e4c9bc7d64161dafd018b965a34fa8ca',
    )
    assert saved['schema'] == 'topomt.benchlab.bend-sections/1'
    assert saved['protocol_sha256'] == study.PROTOCOL
    assert saved['apertures_sha256'] == study.APERTURES
    assert saved['route_sha256'] == study.aperture.BEND
    assert set(saved['scientific_attribution']) == {'python', 'rust'}
    parents = {r['family']: r for r in saved['parents']}
    assert set(parents) == {'channel', 'pocket'}
    channel, pocket = parents['channel'], parents['pocket']
    assert set(channel['openings']) == {'2', '3'} and set(pocket['openings']) == {'1'}
    assert channel['region'] != pocket['region']
    assert saved['counts']['checked_node_witnesses'] == 142
    assert saved['counts']['checked_hull_face_witnesses'] == 13
    cuts = saved['cuts']
    assert len(cuts) == 34
    assert [r['reachable'] for r in cuts[:2] + cuts[-2:]] == [[], [], [3], [3]]
    assert Counter(tuple(r['present']) for r in cuts[2:-2]) == {(): 4, (1,): 26}
    areas = []
    for r in cuts:
        chosen = r['parts'][r['selected']]
        assert chosen['region'] == channel['region']
        assert chosen['openings'] == r['reachable'] == r['channel_openings']
        assert len(r['hits']) == 1 and not r['hits'][0]['coplanar_next']
        assert sorted(p['reference_piece'] for p in r['parts']) == list(
            range(len(r['parts']))
        )
        for i, p in enumerate(r['parts']):
            if i != r['selected']:
                assert p['region'] == pocket['region'] and p['openings'] == [1]
                areas.append(p['area_nm2'])
    assert len(areas) == 30
    assert sum(len(c['boundary']) for c in cuts) == 186
