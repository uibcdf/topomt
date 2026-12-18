"""Physical end and side controls for passage within the captured finite hull."""

from dataclasses import replace
from fractions import Fraction as F

import numpy as np
import pytest

import topomt as tpm
from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab import simple_cubic_lattice as lattice
from devtools.benchlab.boundary_passage import boundary_passage
from devtools.benchlab.junction_reference import _clip
from devtools.benchlab.lateral_barrier import _cover_triangle
from devtools.benchlab.opening_bands import WIDTH
from devtools.benchlab.probe_access_volumes import native_result
from devtools.reference_validator.model import decode_point, decode_scalar
from devtools.reference_validator.verify.geometry import segment_is_free
from tests.test_feature_face_contacts import _result
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import DelaunayFlowNetwork, available_dfnd_backends
from topomt.dfnd.api import _topography_from_dfnd_result

TUBE = 'thin_tube_r35'
ENDS = range(7), range(35, 42)


def _at(topo, point, backend):
    view = topo.get_probe_access_profile(
        puw.quantity(list(point), 'nm'), backend=backend
    )
    return view['samples'][0]


def _patches(side):
    return {r['patch_id'] for r in side}


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('radius,extra', [(0.4, 2), (0.7, 0), (1.4, 0), (1.7, None)])
def test_thin_tube_passage_and_side_exits(radius, extra, backend):
    frozen = catalog.read_reference(TUBE)
    profile = next(p for p in frozen['profiles'] if p['probe_angstroms'] == radius)
    topo = catalog.run(TUBE, radius, backend=backend)
    catalog.inspect(topo, frozen, profile)
    model = catalog._received_model(topo.dfnd, frozen['pdb_sha256']).with_center_hull()
    before = topo.to_records()
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        view = topo.get_boundary_passage(*ENDS)
    assert topo.to_records() == before
    assert puw.get_value(view['probe_radius'], to_unit='angstroms') == pytest.approx(
        radius
    )
    assert view['result_key'] == topo.dfnd.dfn.parameters['result_key']
    assert view['structure_index'] == 0
    assert view['by'] == 'atom' and view['selection'] == [list(s) for s in ENDS]
    sides = view['sides']
    assert [len(side) for side in sides] == {
        0.4: [2, 3],
        0.7: [2, 3],
        1.4: [1, 1],
        1.7: [0, 0],
    }[radius]
    axial = [
        decode_point(profile['named_points'][key]['point'])
        for key in ('lower_end', 'upper_end')
    ]
    assert segment_is_free(model, *axial) == (extra is not None)
    for p, side in zip(axial, sides, strict=True):
        sample = _at(topo, p, backend)
        if extra is None:
            assert sample['access'] == 'excluded' and not side
        else:
            assert sample['access'] == 'open' and _patches(side).intersection(
                sample['patch_ids']
            )
    middle = _at(topo, (0, 0, 0), backend)
    if extra is None:
        assert view['status'] == 'empty_side' and not view['components']
        assert not view['component_ids'] and middle['access'] == 'enclosed'
        return

    assert view['status'] == 'connected'
    (cid,) = view['component_ids']
    comp = view['components'][cid]
    assert comp['component_key'] == middle['component_key']
    assert (
        comp['feature_id'] == middle['feature_id'] and comp['feature_type'] == 'channel'
    )
    assert comp['openings'] == middle['openings']
    assert comp['shared_opening_ids'] == []
    assert len(comp['other_opening_ids']) == extra
    for oid, opening in comp['openings'].items():
        assert topo[opening['mouth_id']].patch_ids == opening['patch_ids']
        assert (oid in comp['other_opening_ids']) == set(opening['patch_ids']).issubset(
            comp['other_patch_ids']
        )
    assert sorted(profile['opening_support_classes']) == sorted(
        [['lower end'], ['upper end']] + [['side']] * extra
    )
    if extra:
        _check_side_segments(topo, profile, model, comp, backend)


def _check_side_segments(topo, profile, model, comp, backend):
    for key in ('radial_x', 'radial_y'):
        ray = profile['checked_paths'][key]
        assert not segment_is_free(model, *map(decode_point, ray['points_nm']))
    exits = {}
    for raw in profile['opening_points_nm']:
        q = decode_point(raw)
        ids = set(_at(topo, q, backend)['patch_ids'])
        for oid in comp['other_opening_ids']:
            if ids.intersection(comp['openings'][oid]['patch_ids']):
                assert segment_is_free(model, (F(0), F(0), q[2]), q)
                exits[oid] = [float(x) * 10 for x in q]
    assert set(exits) == set(comp['other_opening_ids'])
    expected = [[0.69886, -3.17232, -6.38421], [2.84094, -1.44679, 3.20741]]
    np.testing.assert_allclose(sorted(exits.values()), expected, rtol=0, atol=0.000005)


def test_all_end_crossings_must_traverse_a_strip_with_no_lateral_exit():
    """Cover the complete clipped hull independently of DFND patch assignments."""
    frozen = catalog.read_reference(TUBE)
    topo = catalog.run(TUBE, 0.4, backend='python')
    model = catalog._received_model(topo.dfnd, frozen['pdb_sha256']).with_center_hull()
    for profile in frozen['profiles']:
        probe = decode_scalar(profile['probe_nm'])
        assert probe >= model.probe
        assert (
            replace(model, probe=probe).digest
            == profile['checked_center_hull_model_sha256']
        )

    atoms = {a.source_id: a.center for a in model.atoms}
    half = WIDTH / 2
    assert half == F(3, 20)
    assert max(atoms[i][2] for i in ENDS[0]) < -half
    assert min(atoms[i][2] for i in ENDS[1]) > half
    facets = triangles = leaves = depth = 0
    for facet in model.domain.to_record()['certificate']['facets']:
        tri = [atoms[i] for i in facet['source_ids']]
        assert len(tri) == 3
        poly = _clip(_clip(tri, (0, 0, 1, half)), (0, 0, -1, half))
        if not poly:
            continue
        assert len(poly) >= 3
        facets += 1
        for j in range(1, len(poly) - 1):
            part = (poly[0], poly[j], poly[j + 1])
            cover = _cover_triangle(model, part, set(atoms), 8)
            assert cover['state'] == 'covered'
            triangles += 1
            leaves += len(cover['pieces'])
            depth = max(depth, max(len(code) for code, _ in cover['pieces']))
    assert (facets, triangles, leaves, depth) == (24, 48, 297, 5)


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('step', range(1, 6))
def test_lattice_passage_is_independent_of_opening_count(step, backend):
    model = lattice.model_at(step)
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    for axis in range(3):
        ends = [
            [a.source_id for a in model.atoms if a.center[axis] == d]
            for d in (-lattice.D, lattice.D)
        ]
        view = topo.get_boundary_passage(*ends)
        assert lattice._through_lines(model, axis) == (
            4 if view['component_ids'] else 0
        )
        if step >= 4:
            assert view['status'] == 'empty_side' and view['sides'] == [[], []]
            continue
        (cid,) = view['component_ids']
        owner = view['components'][cid]
        assert owner['other_patch_ids']
        if step == 1:
            assert owner['shared_opening_ids'] == [1]
            assert owner['other_opening_ids'] == []
            assert owner['openings'][1]['mouth_id'] is None
        else:
            assert owner['shared_opening_ids'] == []
            assert len(owner['other_opening_ids']) == 16


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_two_independent_ways_and_no_shortcut_via_exterior(backend):
    topo = _result(1.4, backend=backend)
    topo.rename_feature('POC-1', 'east')
    topo.rename_feature('MOU-1', 'exit')
    result = topo.get_boundary_passage([0, 2, 4], [1, 2, 4])
    assert result['component_ids'] == [1, 2]
    assert {c['feature_id'] for c in result['components'].values()} == {'east', 'POC-2'}
    assert 'exit' in {
        o['mouth_id']
        for c in result['components'].values()
        for o in c['openings'].values()
    }
    a, b = map(_patches, result['sides'])
    native = boundary_passage(topo.dfnd, a, b)
    for key in ('sides', 'component_ids', 'status', 'result_key'):
        assert result[key] == native[key]
    reverse = topo.get_boundary_passage(b, a, by='patch')
    assert reverse['components'] == result['components']
    assert reverse['sides'] == result['sides'][::-1]
    left, right = sorted(a)
    separate = topo.get_boundary_passage([left], [right], by='patch')
    assert separate['status'] == 'separate' and not separate['component_ids']
    assert len(separate['components']) == 2
    for radius, status in [(1.0, 'connected'), (1.4, 'separate')]:
        actual = _result(radius, backend=backend).get_boundary_passage(
            [0, 1, 2, 3], [0, 1, 4, 5]
        )
        assert actual['status'] == status


def _filtered_tube():
    return tpm.get_topography(
        str(catalog.PDBS[TUBE]),
        method='dfnd',
        min_size=500,
        probe_radius=puw.quantity(1.4, 'angstroms'),
        connectivity_policy='shared_faces',
        workers=1,
    )


def test_filter_and_completion_credit(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    topo = _filtered_tube()
    with ackredit.session('passage'):
        for _ in range(2):
            view = topo.get_boundary_passage(*ENDS)
            (cid,) = view['component_ids']
            comp = view['components'][cid]
            assert comp['reporting'] == 'below_min_size' and comp['feature_id'] is None
            assert all(o['mouth_id'] is None for o in comp['openings'].values())
            assert view['source_attribution'] == topo.dfnd.attribution
            assert {
                r['context']['method'] for r in tpm.get_attribution(view)['references']
            } == {'component_analysis'}
            comp['openings'].clear()
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    fresh = topo.get_boundary_passage(*ENDS)
    assert fresh['scientific_attribution']['status'] == 'unavailable'
    assert fresh['components'][cid]['openings']


def test_malformed_and_empty_endpoint_support():
    gates = _result(1.4)
    read = gates.get_boundary_passage
    view = read(iter([0, 0, 2, 4]), np.array([], dtype=int))
    assert view['status'] == 'empty_side' and view['selection'] == [[0, 2, 4], []]
    assert view['sides'][0] and not view['sides'][1]
    for bad in (None, False, 4, 'abc', [0, False], [-1], [1.0], [[0]]):
        with pytest.raises(ArgumentError):
            read(bad, [])
    with pytest.raises(ArgumentError):
        read([], [], by='mouth')
    with pytest.raises(ValueError, match='disjoint'):
        read([0, 2, 4], [0, 2, 4])
    with pytest.raises(ValueError, match='atom'):
        read([6], [])
    with pytest.raises(ValueError, match='hull patch'):
        read([], [9999], by='patch')
    graph = gates.dfnd.dfn.region_graph
    inner = next(p['id'] for p in graph['patches'] if not p['on_hull'])
    with pytest.raises(ValueError, match='hull patch'):
        read([inner], [], by='patch')
    with pytest.raises(ValueError, match='shared_faces'):
        tpm.Topography().get_boundary_passage([], [])
    topo = _result(1.4)
    topo.dfnd.dfn.region_graph['openings'].clear()
    with pytest.raises(ValueError):
        topo.get_boundary_passage([], [])


def test_nonconsecutive_source_indices_and_partial_openings():
    data = catalog.run(TUBE, 0.7, backend='python').dfnd
    sites = np.arange(480, 60, -10)
    net = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(data.network.atom_coords, 'nm'),
        puw.quantity(data.network.atom_radii, 'nm'),
        atom_indices=sites.tolist(),
    )
    raw = net.get_topography(query=data.dfn.query, workers=1, backend='python')
    topo = _topography_from_dfnd_result(None, net, raw)
    with pytest.raises(ValueError, match='atom'):
        topo.get_boundary_passage(*ENDS)
    ends = topo.get_boundary_passage(sites[:7], sites[-7:])
    assert ends['status'] == 'connected'
    a, b = ends['sides']
    assert len(a) == 2 and len(b) == 3
    partial = topo.get_boundary_passage(
        [a[0]['patch_id']], [b[0]['patch_id']], by='patch'
    )
    owner = partial['components'][partial['component_ids'][0]]
    assert not owner['other_opening_ids'] and not owner['shared_opening_ids']
    assert set(owner['other_patch_ids']) == _patches(a[1:] + b[1:])


def test_mismatched_patch_cannot_make_a_selected_end_look_blocked():
    topo = _filtered_tube()
    graph = topo.dfnd.dfn.region_graph
    patch = next(p for p in graph['patches'] if p['on_hull'])
    patch['atom_indices'] = [1, 19, 38]
    with pytest.raises(ValueError, match='triangle'):
        topo.get_boundary_passage(*ENDS)
