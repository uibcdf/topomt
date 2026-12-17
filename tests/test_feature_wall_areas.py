"""Recover expanded walls and atomic contact areas on the same wet support."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

import topomt as tpm
from devtools.benchlab import opening_shape as study
from devtools.reference_validator.verify._interval import _exact, _pi, _sqrt
from devtools.reference_validator.verify.corner_volume import _atan
from tests.test_dfnd_contact_controls import _UNIT
from tests.test_feature_face_contacts import _result
from tests.test_feature_opening_areas import _bounds, _overlap, _sum
from tests.test_limiting_contacts import _belt, _benchlab, _tip
from tests.test_opening_shape import ARCHIVES
from topomt import pyunitwizard as puw
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery, available_dfnd_backends
from topomt.dfnd.api import _topography_from_dfnd_result


def _one(network, query):
    raw = network.get_topography(query=query, backend='python', min_size=0)
    topo = _topography_from_dfnd_result(None, network, raw)
    (fid,) = [f.feature_id for f in topo.values() if f.feature_type != 'mouth']
    return topo.get_feature_wall_areas(fid)


def _parts(view):
    atoms, regions = view['atoms'], view['regions']
    assert set(atoms) == {i for row in regions.values() for i in row['atoms']}
    for kind in ('wall', 'contact'):
        for i, atom in atoms.items():
            owners = sorted(rid for rid, r in regions.items() if i in r['atoms'])
            assert owners == atom['region_ids']
            _overlap(
                _bounds(atom[kind]),
                _sum(_bounds(regions[r]['atoms'][i][kind]) for r in owners),
            )
        for row in regions.values():
            _overlap(
                _bounds(row[kind]),
                _sum(_bounds(a[kind]) for a in row['atoms'].values()),
            )
        _overlap(
            _bounds(view[kind]),
            _sum(_bounds(a[kind]) for a in atoms.values()),
            _sum(_bounds(r[kind]) for r in regions.values()),
        )


def test_regular_solid_angles_preserve_original_atom_ids_and_unequal_radii():
    ids = [25, 4, 31, 7]
    net = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)], 'nm'),
        puw.quantity([1 / 8, 2 / 8, 3 / 8, 4 / 8], 'nm'),
        atom_indices=ids,
    )
    view = _one(net, DFNDQuery(probe_radius=1 / 8, connectivity_policy='shared_faces'))
    _parts(view)
    (region,) = view['regions'].values()
    assert region['atom_indices'] == sorted(ids)
    omega = _exact(2) * _atan(_sqrt(F(2), 256) / _exact(5), 256)
    for kind, offset in [('wall', 1), ('contact', 0)]:
        total = _exact(0)
        for j, i in enumerate(ids, start=1):
            expected = omega * _exact(F(j + offset, 8) ** 2)
            lo, hi = _bounds(view['atoms'][i][kind])
            assert lo <= expected.lower <= expected.upper <= hi
            total += expected
        lo, hi = _bounds(view[kind])
        assert lo <= total.lower <= total.upper <= hi


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize(
    'case,probe',
    [
        ('regular_tetrahedron', 1.2),
        ('regular_tetrahedron', 1.4),
        ('separated_gates', 1.0),
        ('separated_gates', 1.4),
    ],
)
def test_match_original_limiting_contacts_on_each_side(case, probe, backend):
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        original, contacts = _benchlab(case, probe)
        topo = _result(probe, name=case, backend=backend, min_size=0)
    before = topo.to_records()
    graph = topo.dfnd.dfn.region_graph
    seen: set[int] = set()
    for f in topo.values():
        if f.feature_type == 'mouth':
            continue
        view = topo.get_feature_wall_areas(f.feature_id)
        assert (
            view['feature_id'] == f.feature_id
            and view['feature_type'] == f.feature_type
        )
        assert view['component_key'] == f.component_key
        assert view['mesh_key'] == topo.dfnd.get_face_contacts()['mesh_key']
        assert view['result_key'] == topo.dfnd.dfn.parameters['result_key']
        assert view['structure_index'] == 0
        assert puw.get_value(
            view['probe_radius'], to_unit='angstroms'
        ) == pytest.approx(probe)
        assert view['regions'].keys() == set(f.region_ids)
        assert not seen.intersection(f.region_ids)
        seen.update(f.region_ids)
        for rid, part in view['regions'].items():
            node = graph['nodes'][rid]
            assert part['witness_nm'] == node['witness_nm']
            assert part['tetrahedron_id'] == node['tetrahedron_id']
            assert (
                part['atom_indices']
                == graph['cells'][node['tetrahedron_id']]['atom_indices']
            )
        (owner,) = [
            c
            for c in original.dfnd.dfn.region_graph['components']
            if c['component_key'] == f.component_key
        ]
        expected = {
            i: r
            for (cid, i), r in contacts.items()
            if cid == owner['id'] and r['kind'] == 'patch'
        }
        assert view['atoms'].keys() == expected.keys()
        for i, atom in view['atoms'].items():
            for kind in ('wall', 'contact'):
                ref = expected[i][kind + '_area_nm2']
                _overlap(_bounds(atom[kind]), (ref.lower, ref.upper))
        if case == 'separated_gates' and probe == 1.4:
            left = all(F(r['witness_nm'][0]) < 0 for r in view['regions'].values())
            assert set(f.atom_indices) == set(range(6))
            assert set(view['atoms']) == ({0, 1, 2, 3} if left else {0, 1, 4, 5})
        _parts(view)
    assert seen == set(range(len(graph['nodes'])))
    assert before == topo.to_records()


@pytest.mark.parametrize('case,radius', study.CUTS)
def test_original_wall_by_atom_and_feature(case, radius):
    blob = study.archive(case, radius).read_bytes()
    assert sha256(blob).hexdigest() == ARCHIVES[case, radius]
    frozen = json.loads(gzip.decompress(blob))
    model, topo, source = study.receive(case, radius, 'python')
    assert source == frozen['source'] and frozen['protocol'] == study.PROTOCOL
    factors = {
        a.source_id: (a.radius / (a.radius + model.probe)) ** 2 for a in model.atoms
    }
    for key, saved in frozen['parents'].items():
        view = topo.get_feature_wall_areas(key)
        assert view['atoms'].keys() == set(map(int, saved['atoms']))
        _overlap(_bounds(view['wall']), tuple(map(F, saved['wall'])))
        for i, atom in view['atoms'].items():
            bounds = tuple(map(F, saved['atoms'][str(i)]))
            _overlap(_bounds(atom['wall']), bounds)
            _overlap(_bounds(atom['contact']), tuple(v * factors[i] for v in bounds))
        _parts(view)


@pytest.mark.parametrize('h', [F(19, 8), F(5, 2) - F(1, 2**24), F(5, 2), F(21, 8)])
def test_remote_site_only_has_area_before_point_tangency(h):
    from devtools.benchlab.exposed_walls import integrate

    model, data = _tip(h)
    view = _one(data.network, data.dfn.query)
    (part,) = view['regions'].values()
    assert 4 not in part['atom_indices']
    assert (4 in part['atoms']) == (h < F(5, 2))
    if 4 in part['atoms']:
        ref = integrate(model, data)[view['component_id']]['walls'][4]
        _overlap(_bounds(part['atoms'][4]['wall']), (ref.lower, ref.upper))
    _parts(view)


@pytest.mark.parametrize('rho', [F(31, 8), F(4), F(33, 8)])
def test_curve_contact_has_zero_area_until_a_belt_opens(rho):
    _, data = _belt(rho)
    view = _one(data.network, data.dfn.query)
    assert (1 in view['atoms']) == (rho > 4)
    if rho > 4:
        expected = _pi(100) * _exact(rho * (rho**2 - 16) / 6 * _UNIT**2)
        lo, hi = _bounds(view['atoms'][1]['wall'])
        assert lo <= expected.lower <= expected.upper <= hi
    _parts(view)


def test_invalid_support_and_exchanged_owners_are_rejected():
    topo = _result(1.4)
    with pytest.raises(ValueError):
        topo.get_feature_wall_areas('MOU-1')
    a, b = topo.dfnd.dfn.region_graph['nodes'][:2]
    a['witness_nm'], b['witness_nm'] = b['witness_nm'], a['witness_nm']
    with pytest.raises(ValueError, match='witness'):
        topo.get_feature_wall_areas('POC-1')
    other = _result(
        1.4,
        name='regular_tetrahedron',
        connectivity_policy='local_capacity',
        dry_adjacency='face',
    )
    with pytest.raises(ValueError, match='shared_faces'):
        other.get_feature_wall_areas(next(iter(other)))


def test_units_renaming_and_unavailable_recording(monkeypatch):
    from topomt import _ackredit

    topo = _result(1.4)
    original = topo.get_feature_wall_areas('POC-1')
    topo.rename_feature('POC-1', 'selected')
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        view = topo.get_feature_wall_areas('selected')
        assert view['feature_id'] == 'selected'
        for kind in ('wall', 'contact'):
            assert _bounds(view[kind]) == _bounds(original[kind])
        assert puw.get_value(
            view['contact']['area'], to_unit='angstroms**2'
        ) == pytest.approx(4.057271)
    assert view['source_attribution'] == topo.dfnd.attribution
    assert view['scientific_attribution']['status'] == 'unavailable'
    next(iter(view['regions'].values()))['witness_nm'].clear()
    assert topo.get_feature_wall_areas('selected')['regions'] == original['regions']


def test_completed_analysis_keeps_its_own_attribution():
    ackredit = pytest.importorskip('ackredit')
    topo = _result(1.4)
    with ackredit.session('wall-areas'):
        for _ in range(2):
            result = topo.get_feature_wall_areas('POC-1')
            assert {
                r['context']['method']
                for r in tpm.get_attribution(result)['references']
            } == {'component_analysis'}


@pytest.mark.parametrize('location', [(4, 4, 4), (2, 2, -5), (2, -3, -4), (-3, -4, 0)])
def test_blocked_interior_test_includes_face_and_edge_minima(location):
    from topomt.dfnd.core.probe_regions import ProbeAtlas
    from topomt.dfnd.core.region_volume import _facets
    from topomt.dfnd.core.region_walls import _cuts_ball

    # The simple tetrahedron lies in the positive octant. Clamping this
    # center to that octant already gives a point in the tetrahedron.
    points = [(0, 0, 0), (16, 0, 0), (0, 16, 0), (0, 0, 16), location]
    ids = (0, 1, 2, 3)
    for radius in (F(5) - F(1, 2**30), F(5), F(5) + F(1, 2**30)):
        atlas = ProbeAtlas(points, [F(1)] * 4 + [radius], F(0))
        vertices = atlas.xyz[:4]
        facets = list(_facets(vertices, atlas.planes(ids).values()))
        expected = sum(min(x, 0) ** 2 for x in location) < radius**2
        assert _cuts_ball(atlas, 4, vertices, facets) == expected


def test_empty_and_numerically_unresolved_surface_pairs_are_distinct():
    from topomt.dfnd.wall_areas import _areas

    for record in _areas([]).values():
        assert _bounds(record) == (0, 0)
    row = _areas([((F(0), F(1, 2**192)), (F(1), F(2)))])
    for record in row.values():
        assert record['status'] == 'unresolved'
        assert record['area'] is None and record['interval'] is not None
