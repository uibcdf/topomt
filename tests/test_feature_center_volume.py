"""Check the public center volume against the frozen gates and direct boxes."""

from collections import defaultdict
from dataclasses import replace
from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab import moment_bounds
from devtools.benchlab import wet_feature_baseline as baseline
from devtools.reference_validator.model import Box, Tetrahedron, point
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify.geometry import contains, point_is_free
from tests.test_feature_face_contacts import _result
from tests.test_regional_moments import _archive
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


def _bounds(row):
    assert row['status'] == 'bounded'
    lo, hi = [F(puw.get_value(q, to_unit='nm**3')) for q in row['interval']]
    assert 0 < lo <= F(puw.get_value(row['volume'], to_unit='nm**3')) <= hi
    assert hi - lo <= F(1, 10**12)
    return lo, hi


def _sum(rows):
    return tuple(map(sum, zip(*rows, strict=True)))


def _overlap(*pairs):
    assert max(lo for lo, _ in pairs) <= min(hi for _, hi in pairs)


def _half(model, atoms, side):
    local = replace(
        model, domain=Tetrahedron(tuple(model.atoms[i].center for i in atoms))
    )
    box = bounding_box(local)
    clip = (
        Box(box.lower, point((0, *box.upper[1:])))
        if side == 'left'
        else Box(point((0, *box.lower[1:])), box.upper)
    )
    result = moment_bounds.subdivide(local, clip, depth=7)
    v = result.values[0]
    assert not result.truncated and v.lower > 0 and v.upper - v.lower <= F(1, 100)
    return v.lower, v.upper


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('radius,state', [(1.0, 'open'), (1.4, 'closed')])
def test_each_pocket_gets_only_its_part_of_both_carriers(backend, radius, state):
    frozen = _archive('separated_gates')[state]
    sections = frozen['sections']
    pdb = tpm.systems['separated_gates']['separated_gates.pdb']
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        checked = baseline.reference(pdb, radius)
        model = checked.model
        assert model.digest == frozen['model_sha256']
        topo = _result(radius, min_size=0, backend=backend)
        baseline._check_model(topo.dfnd, model)
        baseline._incidence(topo.dfnd.dfn.region_graph, checked)
        before = topo.to_records()
        parents = topo.get_features(
            by='type', value='pocket' if radius == 1.4 else 'percolating'
        )
        assert len(parents) == (2 if radius == 1.4 else 1)
        volumes = [topo.get_feature_center_volume(p.feature_id) for p in parents]
        assert topo.to_records() == before
    nodes = sections['whole']['nodes']
    expected = {int(i): tuple(map(F, v[0])) for i, v in nodes.items()}
    by_cell = defaultdict(list)
    measured = {}
    for result in volumes:
        feature = topo[result['feature_id']]
        assert result['component_key'] == feature.component_key
        assert result['result_key'] == topo.dfnd.dfn.parameters['result_key']
        assert result['mesh_key'] == topo.dfnd.get_face_contacts()['mesh_key']
        assert result['structure_index'] == 0
        assert F(puw.get_value(result['probe_radius'], to_unit='nm')) == model.probe
        assert result['regions'].keys() == set(feature.region_ids)
        for rid, record in result['regions'].items():
            assert rid not in measured
            measured[rid] = _bounds(record)
            _overlap(measured[rid], expected[rid])
            atoms = frozen['carriers'][str(rid)]
            assert record['atom_indices'] == atoms
            carrier = record['tetrahedron_id']
            assert carrier == topo.dfnd.dfn.region_graph['nodes'][rid]['tetrahedron_id']
            by_cell[tuple(atoms)].append(rid)
            witness = point(tuple(map(F, record['witness_nm'])))
            assert point_is_free(model, witness)
            assert contains(
                Tetrahedron(tuple(model.atoms[i].center for i in atoms)), witness
            )
            if state == 'closed':
                sign = 1 if witness[0] > 0 else -1
                assert all(sign * F(x) > 0 for x in nodes[str(rid)][1])
                side = 'right' if sign > 0 else 'left'
                _overlap(
                    _bounds(result),
                    tuple(map(F, sections[side]['total'][0])),
                    tuple(map(F, frozen['checks'][side]['values'][0])),
                )
                if len(set(atoms) & {2, 3}) == 1:
                    _overlap(measured[rid], _half(model, atoms, side))
        _overlap(
            _bounds(result),
            _sum(measured[i] for i in feature.region_ids),
            _sum(expected[i] for i in feature.region_ids),
        )
    assert measured.keys() == expected.keys()
    assert sorted(map(len, by_cell.values())) == (
        [1, 1, 2, 2] if state == 'closed' else [1] * 4
    )
    for ids in by_cell.values():
        _overlap(_sum(measured[i] for i in ids), _sum(expected[i] for i in ids))
    _overlap(
        _sum(_bounds(r) for r in volumes),
        tuple(map(F, sections['whole']['total'][0])),
        _sum(tuple(map(F, box['values'][0])) for box in frozen['checks'].values()),
    )


def test_volume_rejects_wrong_support_and_exchanged_witnesses():
    topo = _result(1.4)
    with pytest.raises(ValueError):
        topo.get_feature_center_volume('MOU-1')
    with pytest.raises(ValueError, match='whole tetrahedra'):
        topo.dfnd.solvent_volume_measurement('WET-1', observable='probe_center')
    a, b = topo.dfnd.dfn.region_graph['nodes'][:2]
    a['witness_nm'], b['witness_nm'] = b['witness_nm'], a['witness_nm']
    with pytest.raises(ValueError, match='witness'):
        topo.get_feature_center_volume('POC-1')
    local = _result(
        1.4,
        name='regular_tetrahedron',
        connectivity_policy='local_capacity',
        dry_adjacency='face',
    )
    with pytest.raises(ValueError, match='shared_faces'):
        local.get_feature_center_volume(next(iter(local)))


def test_free_point_outside_carrier_cannot_validate_a_passage():
    topo = _result(1.2, name='regular_tetrahedron')
    topo.dfnd.dfn.region_graph['patches'][0]['witness_nm'] = ['5', '6', '7']
    with pytest.raises(ValueError, match='passage'):
        topo.get_feature_center_volume('PRC-1')


def test_units_rename_and_enclosed_volume_are_independent_of_mouths(monkeypatch):
    from topomt import _ackredit

    topo = _result(1.4, name='regular_tetrahedron')
    reference = topo.get_feature_center_volume('VOI-1')
    topo.rename_feature('VOI-1', 'enclosed')
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        current = topo.get_feature_center_volume('enclosed')
        assert current['feature_id'] == 'enclosed'
        assert _bounds(current) == _bounds(reference)
        assert puw.get_value(
            current['volume'], to_unit='angstroms**3'
        ) == pytest.approx(1000 * float(_bounds(reference)[0]))
        assert current['scientific_attribution']['status'] == 'unavailable'
        assert current['source_attribution'] == topo.dfnd.attribution
    current['regions'][0]['atom_indices'].clear()
    assert topo.dfnd.dfn.region_graph['cells'][0]['atom_indices']


def test_center_volume_credits_the_completed_measurement():
    ackredit = pytest.importorskip('ackredit')
    topo = _result(1.4)
    with ackredit.session('center-volume'):
        out = topo.get_feature_center_volume('POC-1')
    assert out['source_attribution'] == topo.dfnd.attribution
    credit = tpm.get_attribution(out)
    assert credit['status'] == 'recorded'
    assert {ref['context']['method'] for ref in credit['references']} == {
        'component_analysis'
    }


def test_outward_primitive_and_precision_failure_are_explicit():
    from devtools.reference_validator.verify.edge_math import atan_dyadic
    from topomt.dfnd.core.region_volume import _atan_root
    from topomt.dfnd.feature_volume import _measurement

    for v in [F(0), F(1, 2**250), F(1, 13), F(1), F(153, 17), F(2**300)]:
        reference = atan_dyadic(v, 256)
        lo, hi = _atan_root(v * v)
        assert 0 <= lo <= reference.upper and reference.lower <= hi
        assert hi - lo < F(1, 2**160)
    for interval in ((F(0), F(1, 2**200)), (F(1), F(2))):
        unresolved = _measurement(interval)
        assert unresolved['volume'] is None
        assert unresolved['status'] == 'unresolved'
        assert unresolved['interval'] is not None


def test_unequal_corner_sectors_and_one_interior_sphere():
    """Subtract four disjoint spherical sectors and a complete ball by hand."""
    from devtools.reference_validator.verify._interval import _exact, _pi, _sqrt
    from devtools.reference_validator.verify.edge_math import atan_dyadic
    from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
    from topomt.dfnd.api import _topography_from_dfnd_result

    centers = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.25] * 3]
    expanded = (F(1, 8), F(1, 16), F(1, 8), F(3, 32), F(1, 8))
    probe = F(1, 32)
    source = [9, 3, 11, 51, 45]
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(centers, 'nm'),
        puw.quantity([float(r - probe) for r in expanded], 'nm'),
        atom_indices=source,
    )
    query = DFNDQuery(probe_radius=float(probe), connectivity_policy='shared_faces')
    raw = network.get_topography(query=query, backend='python', min_size=0)
    topo = _topography_from_dfnd_result(None, network, raw)
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    result = topo.get_feature_center_volume(parent.feature_id)
    assert {
        a for part in result['regions'].values() for a in part['atom_indices']
    } == set(source)
    # Three congruent corners have solid angle 2 atan(3 - 2 sqrt(2)).
    tangent = _exact(3) - _exact(2) * _sqrt(F(2), 256)
    for t in (tangent.lower, tangent.upper):
        omega = _exact(2) * atan_dyadic(t, 256)
        sectors = omega * _exact(sum(r**3 for r in expanded[1:4]))
        rest = _pi(100) * _exact(expanded[0] ** 3 / 2 + 4 * expanded[4] ** 3)
        expected = _exact(F(1, 6)) - (sectors + rest) / _exact(3)
        lo, hi = _bounds(result)
        assert lo <= expected.lower <= expected.upper <= hi


@pytest.mark.parametrize('radius', [F(0), F(1), F(5, 4), F(3, 2), F(3)])
def test_oriented_face_at_plane_tangency_edge_tangency_and_cut(radius):
    from devtools.reference_validator.verify.edge_volume import triangle_flux
    from topomt.dfnd.core.region_volume import _edge_flux

    triangle = (point((-1, F(3, 4), 1)), point((1, F(3, 4), 1)), point((0, 2, 1)))
    for sign, cycle in [(1, triangle), (-1, triangle[::-1])]:
        expected = triangle_flux(point((0, 0, 0)), radius, cycle, 256)
        lower = upper = F(0)
        for a, b in zip(cycle, cycle[1:] + cycle[:1], strict=True):
            for _, lo, hi in _edge_flux(a, b, (0, 0, 7 * sign), radius):
                lower += lo
                upper += hi
        assert upper - lower < F(1, 2**160)
        _overlap((lower, upper), (expected.lower, expected.upper))
    if radius == F(5, 4):
        parts = list(_edge_flux(*triangle[:2], (0, 0, 1), radius))
        assert [i for i, _, _ in parts] == [0, 1]
        _overlap(parts[0][1:], parts[1][1:])


@pytest.mark.parametrize('name', ['narrow_interval', 'throat_first'])
@pytest.mark.parametrize('stage', ['start', 'lower', 'upper'])
def test_same_throat_volume_on_two_meshes_including_tiny_wet_region(name, stage):
    from devtools.benchlab import throat_volumes as tube
    from devtools.benchlab.probe_access_volumes import native_result
    from topomt.dfnd.api import _topography_from_dfnd_result

    saved = _archive(name)[stage]
    totals = []
    for fixture in (tube.parent.fixture, tube.ref.fixture):
        source = fixture(name)
        row = saved['meshes'][str(len(source.atoms))]
        model = replace(source, probe=F(row['probe_nm']))
        assert model.digest == row['model_sha256']
        network, raw = native_result(model, backend='python')
        topo = _topography_from_dfnd_result(None, network, raw)
        assert topo.dfnd.dfn.parameters['result_key'] == row['key']
        parents = [
            topo.get_feature_center_volume(f.feature_id)
            for f in topo.values()
            if f.feature_type != 'mouth'
        ]
        measured = {}
        for parent in parents:
            for rid, item in parent['regions'].items():
                assert rid not in measured
                measured[rid] = _bounds(item)
                assert item['atom_indices'] == row['carriers'][str(rid)]
        whole = row['sections']['whole']
        assert set(measured) == set(map(int, whole['nodes']))
        for rid, pair in measured.items():
            _overlap(pair, tuple(map(F, whole['nodes'][str(rid)][0])))
        if name == 'narrow_interval' and stage == 'upper' and len(source.atoms) == 20:
            assert 0 < measured[13][0] < measured[13][1] < F(3, 10**30)
        total = _sum(_bounds(p) for p in parents)
        _overlap(total, tuple(map(F, whole['total'][0])))
        totals.append(total)
    _overlap(*totals)
