"""Follow one known center through strict probe queries on the same mesh."""

import gzip
import json
from fractions import Fraction as F

import numpy as np
import pytest

import topomt as tpm
from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab import single_opening as study
from devtools.benchlab.wet_shell_baseline import receive
from tests.test_feature_face_contacts import _result
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery, available_dfnd_backends
from topomt.dfnd.api import _topography_from_dfnd_result


def _nm(value):
    return puw.get_value(value, to_unit='nm')


def _point(x=0):
    return puw.quantity([x, 0, 0], 'nm')


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_shell_follows_the_same_origin_through_closure_and_exclusion(
    backend, monkeypatch
):
    system, ids, model = receive(study.SHELL)
    assert len(ids) == 66
    topo = tpm.get_topography(
        system,
        method='dfnd',
        selection=ids,
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
        min_size=0,
        probe_radius=puw.quantity(float(model.probe), 'nm'),
        backend=backend,
        workers=1,
    )
    parent = topo.dfnd.network
    assert np.array_equal(parent.atom_indices_map, ids)
    old = study.shell.read_model_and_cover()[0]
    assert np.array_equal(
        parent.atom_radii, [np.nextafter(float(a.radius), np.inf) for a in old.atoms]
    )
    assert np.array_equal(
        parent.atom_coords, np.asarray([a.center for a in old.atoms], dtype=float)
    )
    original = topo.to_records()
    calls = []
    before = type(parent).get_topography

    def capture(self, *, query, **kwargs):
        assert self is parent and kwargs['workers'] == 1
        assert query == topo.dfnd.dfn.query.replace(probe_radius=query.probe_radius)
        calls.append(query.probe_radius)
        return before(self, query=query, **kwargs)

    monkeypatch.setattr(type(parent), 'get_topography', capture)
    receipt = (
        study.STUDIES / study.SHELL / 'artifacts/access_bracket_v2/verification.json'
    )
    frozen = json.loads(receipt.read_bytes())
    low = frozen['origin_access_lower_probe']
    high = frozen['origin_enclosed_upper_probe']
    assert frozen['length_unit'] == 'angstroms'
    radii = puw.quantity([5.0, high, 1.4, 3.0, low], frozen['length_unit'])
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        view = topo.get_probe_access_profile(
            _point(), probe_radii=radii, backend=backend
        )
    assert topo.to_records() == original
    expected = sorted(_nm(radii))
    assert calls == expected[1:]
    assert view['structure_index'] == 0 and view['position_nm'] == ['0'] * 3
    assert view['mesh_key'] == topo.dfnd.get_face_contacts()['mesh_key']
    assert view['hull'] == 'interior'
    rows = view['samples']
    assert [_nm(r['probe_radius']) for r in rows] == expected
    assert [r['access'] for r in rows] == [
        'open',
        'open',
        'enclosed',
        'enclosed',
        'excluded',
    ]
    assert [r['fit'] for r in rows] == ['free'] * 4 + ['overlap']
    assert [r['from_capture'] for r in rows] == [True, False, False, False, False]
    assert len({r['result_key'] for r in rows}) == len(rows)
    for hit in rows[:4]:
        assert hit['reporting'] == 'registered'
        assert hit['component_key'] and hit['region_ids']
        if hit['access'] == 'open':
            (opening,) = hit['openings'].values()
            assert opening['atom_indices'] == [6, 7, 8]
            assert opening['mouth_id'] and hit['feature_type'] == 'pocket'
        else:
            assert hit['openings'] == {} and hit['feature_type'] == 'void'
    assert (
        rows[-1]['feature_id']
        is rows[-1]['component_id']
        is rows[-1]['openings']
        is None
    )
    escape = view['escape']
    assert escape['status'] == 'bracketed'
    assert _nm(escape['largest_open']) == expected[1]
    assert _nm(escape['smallest_enclosed']) == expected[2]
    lo, hi = map(_nm, view['fit_limit_interval'])
    assert tuple(map(_nm, view['enclosed_interval'])) == (expected[2], lo)
    assert 0.416 < lo <= hi < 0.417 and hi - lo <= 1e-12
    for a in model.atoms:
        squared = sum(x * x for x in a.center)
        assert (F(lo) + a.radius) ** 2 <= squared
    assert any(
        (F(hi) + a.radius) ** 2 >= sum(x * x for x in a.center) for a in model.atoms
    )


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_split_shared_faces_are_owned_by_the_correct_pocket(backend):
    topo = _result(1.4, backend=backend)
    topo.rename_feature('POC-1', 'right')
    topo.rename_feature('MOU-1', 'exit')
    groups = []
    for x in [-4, 4]:
        position = puw.quantity([x, 0, 1], 'angstroms')
        view = topo.get_probe_access_profile(
            position, probe_radii=puw.quantity([1.4, 1.0], 'angstroms'), backend=backend
        )
        small, large = view['samples']
        assert view['escape']['status'] == 'lower_bound_only'
        assert view['escape']['smallest_enclosed'] is None
        assert len(large['region_ids']) == len(large['tetrahedron_ids']) == 2
        assert len(large['patch_ids']) == 1
        assert large['feature_id'] == ('right' if x > 0 else 'POC-2')
        assert (
            large['openings']
            == topo.get_feature_depth_profile(large['feature_id'])['openings']
        )
        assert small['feature_type'] == 'percolating'
        assert all(o['mouth_id'] is None for o in small['openings'].values())
        assert len(small['openings']) == 1
        groups.append((small['component_key'], large['component_key']))
    assert groups[0][0] == groups[1][0] and groups[0][1] != groups[1][1]


def _tetra():
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity([[0, 0, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2]], 'nm'),
        puw.quantity([0.25] * 4, 'nm'),
        atom_indices=[13, 3, 22, 7],
    )
    query = DFNDQuery(probe_radius=0.25, connectivity_policy='shared_faces')
    raw = network.get_topography(query=query, backend='python', workers=1)
    return _topography_from_dfnd_result(None, network, raw)


def test_fit_loss_at_exact_contact_does_not_establish_enclosure():
    topo = _tetra()
    view = topo.get_probe_access_profile(
        _point(0.5),
        probe_radii=puw.quantity([np.nextafter(0.25, 0), 0.25, 0.375], 'nm'),
    )
    assert view['hull'] == 'boundary'
    assert tuple(map(_nm, view['fit_limit_interval'])) == (0.25, 0.25)
    assert [s['fit'] for s in view['samples']] == ['free', 'contact', 'overlap']
    assert [s['access'] for s in view['samples']] == ['open', 'excluded', 'excluded']
    assert view['escape']['status'] == 'lower_bound_only'
    assert view['escape']['smallest_enclosed'] is None
    outside = topo.get_probe_access_profile(_point(3))
    assert view['enclosed_interval'] is outside['enclosed_interval'] is None
    assert outside['escape']['status'] == 'outside'
    assert outside['samples'][0]['access'] == 'outside'


def test_unknown_location_cannot_close_an_exit(monkeypatch):
    topo = _tetra()
    monkeypatch.setitem(topo.dfnd.dfn.region_graph['cells'][0], 'region_ids', [])
    view = topo.get_probe_access_profile(_point(1))
    (row,) = view['samples']
    assert row['access'] == 'unresolved' and row['reason']
    assert row['openings'] is None and row['feature_id'] is None
    assert view['escape']['status'] == 'unresolved'
    assert view['enclosed_interval'] is None


def test_explicit_radii_do_not_insert_the_captured_probe():
    topo = _tetra()
    radii = puw.quantity([0.35, 0.125], 'nm')
    view = topo.get_probe_access_profile(_point(1), probe_radii=radii)
    assert [_nm(row['probe_radius']) for row in view['samples']] == [0.125, 0.35]
    assert not any(row['from_capture'] for row in view['samples'])
    at_atom = topo.get_probe_access_profile(_point())
    assert tuple(map(_nm, at_atom['fit_limit_interval'])) == (-0.25, -0.25)
    assert at_atom['escape']['status'] == 'unresolved'
    assert at_atom['enclosed_interval'] is None


def test_openings_must_be_reachable_from_the_anchor(monkeypatch):
    from topomt.dfnd import probe_access

    topo = _result(1.4)
    original = probe_access._crossing_kernel

    def disconnected(graph, comp):
        neighbors, boundary = original(graph, comp)
        assert len(neighbors) > 1
        for adjacent in neighbors.values():
            adjacent.clear()
        return neighbors, boundary

    monkeypatch.setattr(probe_access, '_crossing_kernel', disconnected)
    with pytest.raises(ValueError, match='disconnected'):
        topo.get_probe_access_profile(puw.quantity([4, 0, 1], 'angstroms'))


def test_incomplete_or_invalid_inputs_are_not_read_as_enclosure():
    topo = _tetra()
    for position in (
        [0, 0, 0],
        puw.quantity([1, 2, 3], 'ps'),
        puw.quantity([1, 2], 'nm'),
        _point(float('inf')),
    ):
        with pytest.raises(ArgumentError):
            topo.get_probe_access_profile(position)
    for radii in (
        [1, 2],
        puw.quantity([1, 2], 'ps'),
        puw.quantity(1, 'nm'),
        *(puw.quantity(v, 'nm') for v in ([], [1, 1], [-1, 1], [np.nan], [[1]])),
    ):
        with pytest.raises(ArgumentError):
            topo.get_probe_access_profile(_point(1), probe_radii=radii)
    with pytest.raises(ArgumentError):
        topo.get_probe_access_profile(_point(1), backend='invalid')
    with pytest.raises(ValueError, match='shared_faces'):
        tpm.Topography().get_probe_access_profile(_point(1))
    topo.dfnd.dfn.region_graph['openings'].clear()
    with pytest.raises(ValueError):
        topo.get_probe_access_profile(_point(1))


def test_size_filter_hides_only_the_registration():
    topo = _result(1.4, min_size=100)
    point = puw.quantity([4, 0, 1], 'angstroms')
    (row,) = topo.get_probe_access_profile(point)['samples']
    assert row['access'] == 'open' and row['reporting'] == 'below_min_size'
    assert row['feature_id'] is row['feature_type'] is None
    assert len(row['openings']) == 1
    assert all(o['mouth_id'] is None for o in row['openings'].values())


def test_removing_the_parent_leaves_the_physical_opening():
    topo = _tetra()
    point = _point(1)
    (before,) = topo.get_probe_access_profile(point)['samples']
    topo.remove_feature(before['feature_id'])
    (after,) = topo.get_probe_access_profile(point)['samples']
    assert after['reporting'] == 'unregistered' and after['feature_id'] is None
    assert after['access'] == before['access'] == 'open'
    assert after['component_key'] == before['component_key']
    assert after['openings'].keys() == before['openings'].keys()


def test_clearance_can_be_limited_by_an_atom_outside_the_carrier():
    xyz = [[0, 0, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2], [0, 0, -1]]
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(xyz, 'nm'), puw.quantity([0.125] * 4 + [2], 'nm')
    )
    query = DFNDQuery(probe_radius=0.125, connectivity_policy='shared_faces')
    raw = network.get_topography(query=query, backend='python', workers=1)
    topo = _topography_from_dfnd_result(None, network, raw)
    view = topo.get_probe_access_profile(puw.quantity([0.5, 0.5, 0.25], 'nm'))
    (row,) = view['samples']
    (tid,) = row['tetrahedron_ids']
    assert sorted(network.tetra_atoms[tid]) == [0, 1, 2, 3]
    assert row['access'] == 'excluded'
    lo, hi = map(_nm, view['fit_limit_interval'])
    assert lo <= hi < 0
    assert (F(lo) + 2) ** 2 <= F(33, 16) <= (F(hi) + 2) ** 2


def test_same_position_cannot_reopen_when_the_probe_grows(monkeypatch):
    from topomt.dfnd import probe_access

    topo = _tetra()
    original = probe_access._sample

    def inverted(*args, **kwargs):
        row, point, hull = original(*args, **kwargs)
        if row['from_capture']:
            row.update(access='enclosed', openings={})
        return row, point, hull

    monkeypatch.setattr(probe_access, '_sample', inverted)
    with pytest.raises(ValueError, match='nesting'):
        topo.get_probe_access_profile(
            _point(1), probe_radii=puw.quantity([0.25, 0.3], 'nm')
        )


def test_reuse_and_optional_credit(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    topo = _tetra()
    with ackredit.session('probe-access'):
        for _ in range(2):
            result = topo.get_probe_access_profile(_point(1))
            refs = tpm.get_attribution(result)['references']
            assert {'dfnd', 'component_analysis'} <= {
                r['context']['method'] for r in refs
            }
            assert result['source_attribution'] == topo.dfnd.attribution
            result['samples'][0]['openings'].clear()
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    fresh = topo.get_probe_access_profile(_point(1))
    assert fresh['scientific_attribution']['status'] == 'unavailable'
    assert fresh['samples'][0]['openings']


@pytest.mark.parametrize('case', [study.WELL, study.GROOVE])
def test_depressions_preserve_position_even_when_the_well_splits(case):
    archive = json.loads(gzip.decompress(study.ARCHIVE.read_bytes()))[case]
    assert archive['cover']['status'] == 'no_trapping'
    first, last = archive['profiles']
    topo = catalog.run(case, 1.4, backend='python')
    catalog.inspect(
        topo, catalog.read_reference(case), catalog.read_reference(case)['profiles'][0]
    )
    parents = set()
    for name, start in first['stations'].items():
        end = last['stations'][name]
        pos = puw.quantity(list(map(F, start['nm'])), 'nm')
        view = topo.get_probe_access_profile(
            pos, probe_radii=puw.quantity([1.4, 2.2], 'angstroms'), backend='python'
        )
        assert view['position_nm'] == start['nm'] == end['nm']
        assert view['escape']['status'] == 'lower_bound_only'
        for sample, saved in zip(view['samples'], [start, end], strict=True):
            assert sample['access'] == saved['access']
            assert sample['feature_id'] == saved['feature_id']
            assert sample['region_ids'] == saved.get('region_ids', [])
        if name.endswith(' inside'):
            parents.add(view['samples'][1]['component_key'])
    if case == study.WELL:
        assert len(parents) == 2


@pytest.mark.parametrize('case', ['narrow', 'wide'])
def test_flasks_distinguish_enclosure_from_loss_of_a_previous_exit(case):
    from devtools.benchlab import flask_necks as flasks
    from devtools.benchlab.probe_access_volumes import native_result

    model = flasks.fixture(case)
    path = study.STUDIES / f'flask_neck_{case}/reference_v1.json.gz'
    frozen = json.loads(gzip.decompress(path.read_bytes()))
    assert frozen['model_sha256'] == model.digest
    topo = _topography_from_dfnd_result(None, *native_result(model, backend='python'))
    view = topo.get_probe_access_profile(_point())
    (sample,) = view['samples']
    assert sample['access'] == frozen['chamber_access']
    assert sample['fit'] == 'free' and view['hull'] == 'interior'
    if case == 'narrow':
        assert view['escape']['status'] == 'upper_bound_only'
        assert _nm(view['enclosed_interval'][0]) == _nm(sample['probe_radius'])
        assert sample['feature_type'] == 'void' and sample['openings'] == {}
    else:
        assert view['enclosed_interval'] is None
        assert view['escape']['status'] == 'lower_bound_only'
        assert sample['feature_type'] == 'pocket' and len(sample['openings']) == 1
