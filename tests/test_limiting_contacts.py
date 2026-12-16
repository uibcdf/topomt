"""Separate mesh support, limiting contact and positive-area walls."""

from fractions import Fraction as F
from hashlib import sha256

import pytest

import topomt as tpm
from devtools.benchlab import limiting_contacts
from devtools.benchlab.catalog_topology import _received_model
from devtools.benchlab.component_shore_reach import _verified_regions
from devtools.benchlab.exposed_walls import integrate
from devtools.benchlab.limiting_contacts import _at_limit, _contacts, _section
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify._interval import _exact, _pi
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
)
from tests.test_component_shore_reach import _query
from tests.test_dfnd_contact_controls import _FIVE, _UNIT
from tests.test_swept_component import _split
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery
from topomt.features import Pocket

_INPUTS = {
    'regular_tetrahedron': '17eeb38f00de48c0db1d2ae0e28027f96f8b4f12da120e1e3b3a1c54683a841d',
    'separated_gates': '643643ccbb4820cbc4e7f19e4b226bba1bad420ffeef06893d37188fd0fe8132',
}


def _benchlab(case, probe):
    path = tpm.systems[case][case + '.pdb']
    digest = sha256(path.read_bytes()).hexdigest()
    assert digest == _INPUTS[case]
    query = DFNDQuery(
        probe_radius=puw.quantity(probe, 'angstroms'),
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
    )
    topo = tpm.get_topography(
        str(path), method='dfnd', query=query, backend='python', workers=1
    )
    model = _received_model(topo.dfnd, digest).with_center_hull()
    return topo, _contacts(model, topo.dfnd)


@pytest.mark.parametrize('probe,openings', [(1.2, 4), (1.4, 0), (1.7, 0)])
def test_benchlab_tetrahedron_has_four_walls_until_the_last_position_is_lost(
    probe, openings
):
    topo, rows = _benchlab('regular_tetrahedron', probe)
    assert len(topo.dfnd.raw['region_graph']['openings']) == openings
    if probe == 1.7:
        assert not rows and not topo.dfnd.dfn.components.wet
        return
    assert {atom for cid, atom in rows} == set(range(4))
    assert all(row['kind'] == 'patch' for row in rows.values())
    areas = [r['contact_area_nm2'] for r in rows.values()]
    assert 0 < max(a.lower for a in areas) <= min(a.upper for a in areas)


@pytest.mark.parametrize('probe', [1.0, 1.4])
def test_benchlab_gates_attribute_only_the_wall_on_the_correct_side(probe):
    topo, rows = _benchlab('separated_gates', probe)
    graph = topo.dfnd.raw['region_graph']
    groups = []
    for parent in graph['components']:
        cid = parent['id']
        group = {
            i + 1 for (k, i), r in rows.items() if k == cid and r['kind'] == 'patch'
        }
        groups.append(group)
        assert all(rows[cid, i]['mesh_member'] for i in range(6))
        if probe == 1.4:
            xs = [F(graph['nodes'][i]['witness_nm'][0]) for i in parent['region_ids']]
            assert max(xs) < 0 or min(xs) > 0
            assert group == ({1, 2, 3, 4} if max(xs) < 0 else {1, 2, 5, 6})
            (pocket,) = [
                f
                for f in topo.features.values()
                if isinstance(f, Pocket)
                and set(f.region_ids) == set(parent['region_ids'])
            ]
            assert set(pocket.atom_indices) == set(range(6))
            for i in range(6):
                if i + 1 not in group:
                    assert rows[cid, i]['kind'] == 'excluded'
    expected = [{1, 2, 3, 4, 5, 6}] if probe == 1.0 else [{1, 2, 3, 4}, {1, 2, 5, 6}]
    assert sorted(map(sorted, groups)) == sorted(map(sorted, expected))


def _tip(h, radius=F(2), probe=F(17, 4)):
    sites = [*_FIVE[:4], point((0, 0, -h * _UNIT))]
    return _query(sites, [radius * _UNIT] * 5, probe * _UNIT, (1, 1))


def _axis(z):
    return point((0, 0, z * _UNIT))


def _belt(rho):
    xyz = [(-3, 0, 0), (0, 0, 0), (3, 0, 0), (0, 16, 0), (0, 0, 16)]
    sites = [point([v * _UNIT for v in row]) for row in xyz]
    probe = F(7, 2)
    radii = [(r - probe) * _UNIT for r in (5, rho, 5, 4, 4)]
    return _query(sites, radii, probe * _UNIT, (1, 1))


@pytest.mark.parametrize(
    'rho, kind',
    [
        (F(31, 8), 'excluded'),
        (F(4), 'curve'),
        (F(33, 8), 'patch'),
    ],
)
def test_collinear_sites_bound_a_quarter_circle_or_a_spherical_belt(rho, kind):
    model, data = _belt(rho)
    row = _contacts(model, data)[1, 1]
    assert row['kind'] == kind and row['mesh_member']
    # Both outer atoms require 6 |x| <= rho**2 - 16. The hull retains
    # a quarter of the band, whose area per unit height is pi*rho/2.
    half_width = max(F(), rho**2 - 16) / 6
    expected = _pi(64) * _exact(rho * half_width * _UNIT**2)
    actual = row['wall_area_nm2']
    assert actual.lower <= expected.upper and expected.lower <= actual.upper
    if kind == 'patch':
        assert actual.lower > 0
        assert row['contact_area_nm2'] == actual * _exact(F(5, 33) ** 2)
    else:
        assert row['contact_area_nm2'] == actual == _exact(0)
    if kind == 'curve':
        # All three sites touch at each point of the quarter circle.
        regions = _verified_regions(model, data.raw['region_graph'])
        assert len(regions) == 2 and regions.keys() == row['regions'].keys()
        for i, local in regions.items():
            for y, z in ((4, 0), (F(12, 5), F(16, 5)), (0, 4)):
                x = point((0, y * _UNIT, z * _UNIT))
                result = _at_limit(local, i, x)
                assert set(result['contacts_nm']) == {0, 1, 2}
                assert result['contacts_nm'][1] == point([v / 8 for v in x])


@pytest.mark.parametrize(
    'h, radius, probe, kind',
    [
        (F(21, 8), F(5, 2), F(7, 2), 'patch'),
        (F(19, 8), F(2), F(17, 4), 'patch'),
        (F(5, 2), F(2), F(17, 4), 'isolated'),
        (F(21, 8), F(2), F(17, 4), 'excluded'),
    ],
)
def test_opposite_atom_can_have_a_patch_a_single_point_or_no_contact(
    h, radius, probe, kind
):
    model, data = _tip(h, radius, probe)
    graph = data.raw['region_graph']
    (wet,) = graph['components']
    (i,) = wet['region_ids']
    row = _contacts(model, data)[wet['id'], 4]
    assert row['kind'] == kind and not row['mesh_member']
    assert row['contact_area_nm2'] == row['wall_area_nm2'] * _exact(
        (radius / (radius + probe)) ** 2
    )
    # The body still reaches through the base in all three regimes.
    if radius == 2:
        assert point_is_free(model, _axis(4))
        assert _squared(_axis(4), _axis(-F(1, 8))) < model.probe**2
    x = _axis(radius + probe - h)
    local = _verified_regions(model, graph)[i]
    result = _at_limit(local, i, x)
    if kind == 'excluded':
        assert result is None and not row['regions']
        assert row['wall_area_nm2'] == _exact(0)
        return
    assert result['contacts_nm'][4] == _axis(radius - h)
    assert _at_limit(local, i + 1, x) is None
    assert contains(
        Tetrahedron((*_FIVE[:3], model.atoms[4].center)), result['contacts_nm'][4]
    )
    assert row['regions'][i]['kind'] == kind
    if kind == 'patch':
        assert set(result['contacts_nm']) == {4}
        assert row['wall_area_nm2'].lower > 0
        outside, inside = row['regions'][i]['chord_nm']
        assert point_is_free(local[0], outside)
        assert _squared(inside, model.atoms[4].center) < ((radius + probe) * _UNIT) ** 2
        for end, q in zip((outside, inside), row['regions'][i]['contact_chord_nm']):
            assert (
                _squared(q, model.atoms[4].center)
                == _squared(end, model.atoms[4].center)
                * (radius / (radius + probe)) ** 2
            )
    else:
        assert set(result['contacts_nm']) == {0, 1, 2, 4}
        assert row['wall_area_nm2'] == _exact(0)
        assert row['regions'][i]['limit_nm'] == x
        assert row['regions'][i]['approach_site'] != 4
    for k in (1, 12, 64):
        y = point([a + (b - a) / 2**k for a, b in zip(x, result['approach_nm'])])
        assert point_is_free(local[0], y)
    assert _at_limit(local, i, _axis(4)) is None


def test_shared_wet_carriers_keep_opposite_owners_and_disjoint_surface_areas():
    model, data = _split()
    graph = data.raw['region_graph']
    a, b = graph['components']
    rows = _contacts(model, data)
    totals = integrate(model)[0]['walls']
    exclusive: list[int] = []
    for parent in (a, b):
        own = {
            i
            for (k, i), row in rows.items()
            if k == parent['id'] and row['kind'] == 'patch'
        }
        assert {1, 4, 5} <= own and len(own) == 4
        exclusive.extend(own - {1, 4, 5})
        for i in (0, 2):
            row = rows[parent['id'], i]
            assert row['mesh_member']
            assert set(row['regions']) <= set(parent['region_ids'])
            if i not in own:
                assert row['kind'] == 'excluded'
    assert sorted(exclusive) == [0, 2]
    for atom in model.atoms:
        combined = sum(
            (rows[p['id'], atom.source_id]['wall_area_nm2'] for p in (a, b)), _exact(0)
        )
        total = totals.get(atom.source_id, _exact(0))
        assert combined.lower <= total.upper and total.lower <= combined.upper


def test_whole_hull_and_mesh_must_agree_even_on_a_zero_area_contact(monkeypatch):
    model, data = _tip(F(5, 2))
    original = limiting_contacts._local_contacts

    def drop_tangency(local, region_id):
        result = original(local, region_id)
        if local[0].domain == model.domain:
            result.pop(4)
        return result

    monkeypatch.setattr(limiting_contacts, '_local_contacts', drop_tangency)
    with pytest.raises(ArithmeticError, match='hull'):
        _contacts(model, data)


def test_wall_flux_cannot_turn_a_point_into_a_patch(monkeypatch):
    model, data = _tip(F(5, 2))
    row = integrate(model, data)
    row[1]['walls'][4] = _exact(F(1, 100))
    monkeypatch.setattr(limiting_contacts, 'integrate', lambda *args: row)
    with pytest.raises(ArithmeticError, match='flux'):
        _contacts(model, data)


@pytest.mark.parametrize('sign, kind', [(-1, 'patch'), (1, 'excluded')])
def test_dimension_is_stable_either_side_of_an_exact_threshold(sign, kind):
    model, data = _tip(F(5, 2) + F(sign, 2**24))
    row = _contacts(model, data)[1, 4]
    assert row['kind'] == kind
    if kind == 'patch':
        wall = row['wall_area_nm2']
        assert 0 < wall.lower <= wall.upper < F(1, 10**16)


def test_same_expanded_spheres_keep_center_wall_but_change_physical_area():
    a = _contacts(*_tip(F(19, 8)))[1, 4]
    b = _contacts(*_tip(F(19, 8), F(5, 2), F(15, 4)))[1, 4]
    assert a['kind'] == b['kind'] == 'patch'
    assert a['wall_area_nm2'] == b['wall_area_nm2']
    assert a['contact_area_nm2'] * _exact(F(25, 16)) == b['contact_area_nm2']


def test_a_tied_face_can_cut_a_circle_a_point_or_nothing():
    # A full square of possible approach points. Every corner lies
    # outside the sphere, so the minimum must include the face interior.
    for z, kind in ((F(1, 2), 'curve'), (F(1), 'isolated'), (F(2), 'excluded')):
        vertices = tuple(
            point((u, v, z)) for u, v in ((1, 1), (-1, 1), (1, -1), (-1, -1))
        )
        result = _section(vertices, (), point((0, 0, 0)), F(1))
        assert result['kind'] == kind
        if kind == 'isolated':
            assert result['limit_nm'] == point((0, 0, 1))
