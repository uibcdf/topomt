"""Check probe-center first moments, centroid membership and independent witnesses."""

from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab import cavity_shape as cavity
from devtools.benchlab import shape_study as study
from tests.test_feature_center_volume import _bounds, _overlap, _sum
from tests.test_feature_face_contacts import _result
from tests.test_regional_moments import _archive
from tests.test_shape_study import _saved
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.core.probe_regions import ProbeAtlas


def _parts(data):
    from topomt.dfnd.core.region_volume import _cell_integrals

    net = data.network
    atlas = ProbeAtlas(net.atom_coords, net.atom_radii, data.dfn.query.probe_radius)
    graph = data.dfn.region_graph
    parts = {}
    for cell in graph['cells']:
        if members := cell['region_ids']:
            ids = tuple(sorted(map(int, net.tetra_atoms[cell['tetrahedron_id']])))
            volumes, moments = _cell_integrals(atlas, ids, graph, members, first=True)
            for rid in members:
                assert rid not in parts
                parts[rid] = (volumes[rid], *moments[rid])
    return atlas, parts


def _compare(raw, reference):
    for pair, expected in zip(raw, reference[:4], strict=True):
        assert 0 <= pair[1] - pair[0] <= F(1, 10**12)
        _overlap(pair, tuple(map(F, expected)))


def _check_center(data, result, prior):
    centroid = result['centroid']
    assert centroid['status'] == 'bounded'
    assert centroid['location'] == prior['location']['status']
    assert centroid['component_id'] == prior['location'].get('component')
    lo, hi = [puw.get_value(q, to_unit='nm') for q in centroid['interval']]
    pos = puw.get_value(centroid['coordinates'], to_unit='nm')
    for a, b, x, ref in zip(lo, hi, pos, prior['shape']['center_nm'], strict=True):
        assert a <= x <= b and F(b) - F(a) <= F(1, 10**9)
        _overlap((F(a), F(b)), tuple(map(F, ref)))
    if centroid['location'] == 'free':
        assert (
            locate_anchor(data, centroid['coordinates'])['component_id']
            == result['component_id']
        )
    rid = centroid['witness_region_id']
    checked = locate_anchor(data, centroid['witness'])
    assert checked['anchor_nm'] == result['regions'][rid]['witness_nm']
    assert checked['component_id'] == result['component_id']
    assert rid in checked['region_ids']


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('radius,stage', [(1.0, 'open'), (1.4, 'closed')])
def test_centroid_belongs_to_the_measured_space_only_when_free(backend, radius, stage):
    frozen = _archive('separated_gates')[stage]
    prior = _saved('paired')['gates'][stage]
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        topo = _result(radius, backend=backend, min_size=0)
    parents = [f for f in topo.values() if f.feature_type != 'mouth']
    assert len(parents) == (1 if stage == 'open' else 2)
    for f in parents:
        fid = f.feature_id
        default = topo.get_feature_center_volume(fid)
        assert 'centroid' not in default
        with puw.context(standard_units=['pm', 'fs', 'radians']):
            result = topo.get_feature_center_volume(fid, include_centroid=True)
            assert _bounds(default) == _bounds(result)
            assert default['regions'] == result['regions']
            label = 'whole'
            if stage == 'closed':
                (label,) = [
                    k
                    for k in ('left', 'right')
                    if prior[k]['location']['component'] == result['component_id']
                ]
            _check_center(topo.dfnd, result, prior[label])
    _, parts = _parts(topo.dfnd)
    original = frozen['sections']['whole']['nodes']
    assert parts.keys() == set(map(int, original))
    for rid, raw in parts.items():
        _compare(raw, original[str(rid)])


@pytest.mark.parametrize(
    'case,radius',
    [('oblate_void', 1.4), ('void_with_island', 1.4), ('void_with_island', 2.2)],
)
def test_each_void_retains_its_checked_witness(case, radius):
    name = case if case == 'oblate_void' else case + '_' + str(radius).replace('.', '_')
    prior = _saved(name)['profiles'][str(radius)]
    receipt = cavity.catalog.read_reference(case)
    (profile,) = [p for p in receipt['profiles'] if p['probe_angstroms'] == radius]
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        topo = cavity.catalog.run(case, radius, backend='python')
    assert cavity.catalog.inspect(topo, receipt, profile) == prior['counts']
    assert topo.dfnd.dfn.parameters['result_key'] == prior['key']
    parts = {p['component']: p for p in prior['components'].values()}
    for f in topo.get_features(by='type', value='void'):
        result = topo.get_feature_center_volume(f.feature_id, include_centroid=True)
        part = parts.pop(result['component_id'])
        _overlap(_bounds(result), tuple(map(F, part['moments'][0])))
        _check_center(topo.dfnd, result, part)
        assert result['centroid']['witness_region_id'] == part['witness']['node']
        assert (
            list(map(str, puw.get_value(result['centroid']['witness'], to_unit='nm')))
            == part['witness']['point_nm']
        )
    assert not parts


@pytest.mark.parametrize('variant', ['tight', 'wide'])
def test_chamber_centroids_on_fixed_box_unions(variant):
    from devtools.benchlab import chamber_shape as chamber
    from topomt.dfnd.feature_volume import _centroid_bounds, _location

    saved = _saved(variant)
    checked = _saved('seams')[variant]
    original = saved['meshes']['original']
    model = chamber.cuts.reserve(tighter_north=variant == 'tight')
    data = chamber.native_data(model, backend='python')
    assert original['key'] == checked['key'] == data.dfn.parameters['result_key']
    assert original['model_sha256'] == model.digest
    _, boxes = chamber.cuts.clips(chamber.cuts.inputs(variant)['partition'])
    atlas, parts = _parts(data)
    groups = {}
    for name, group in original['groups'].items():
        local = [parts.pop(i) for i in group['members']]
        raw = tuple(_sum(row) for row in zip(*local, strict=True))
        _compare(raw, group['moments'])
        _compare(raw, saved['direct'][name])
        groups[name] = raw
    assert len(groups) == 9 and not parts
    assert len(saved['supports']) == 20
    for tag, row in saved['supports'].items():
        assert len(set(row['clips'])) == len(row['clips'])
        raw = tuple(
            _sum(col) for col in zip(*(groups[k] for k in row['clips']), strict=True)
        )
        _compare(raw, row['moments'])
        bounds = _centroid_bounds(raw[0], raw[1:])
        expected = checked['locations'][tag]
        assert _location(data, atlas, bounds, expected['component']) == (
            'free',
            expected['component'],
        )
        xyz = [(F(lo), F(hi)) for lo, hi in bounds]
        clips = [boxes[k] for k in row['clips']]
        assert (
            study.shape_bounds.clearance(model, xyz, clips)
            == expected['status']
            == 'free'
        )
        if tag in ('east_2+east_3', 'west_1+west_2'):
            assert all(
                study.shape_bounds.clearance(model, xyz, [box]) != 'free'
                for box in clips
            )


def test_opt_in_is_explicit_and_attributed_once(monkeypatch):
    from topomt import _ackredit

    topo = _result(1.4)
    with pytest.raises(TypeError, match='include_centroid'):
        topo.get_feature_center_volume('POC-1', include_centroid='false')
    ackredit = pytest.importorskip('ackredit')
    with ackredit.session('centroid'):
        result = topo.get_feature_center_volume('POC-1', include_centroid=True)
    assert result['source_attribution'] == topo.dfnd.attribution
    assert {
        r['context']['method'] for r in tpm.get_attribution(result)['references']
    } == {'component_analysis'}
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    out = topo.get_feature_center_volume('POC-1', include_centroid=True)
    assert out['scientific_attribution']['status'] == 'unavailable'
    assert out['centroid']['location'] == 'free'


def test_missing_precision_keeps_the_witness_and_the_standard_volume(monkeypatch):
    from topomt.dfnd import feature_volume
    from topomt.dfnd.core import region_volume

    topo = _result(1.4)
    with monkeypatch.context() as context:
        context.setattr(region_volume, '_first_flux', None)
        plain = topo.get_feature_center_volume('POC-1')
    monkeypatch.setattr(feature_volume, '_centroid_bounds', lambda *_: None)
    result = topo.get_feature_center_volume('POC-1', include_centroid=True)
    assert _bounds(result) == _bounds(plain)
    mean = result['centroid']
    assert mean['status'] == mean['location'] == 'unresolved'
    assert mean['interval'] is mean['coordinates'] is mean['component_id'] is None
    assert (
        locate_anchor(topo.dfnd, mean['witness'])['component_id']
        == result['component_id']
    )


def test_off_center_ball_displaces_the_mean_by_its_excluded_volume():
    from devtools.reference_validator.verify._interval import _exact, _pi, _sqrt
    from devtools.reference_validator.verify.edge_math import atan_dyadic
    from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
    from topomt.dfnd.api import _topography_from_dfnd_result

    # Four congruent removed sectors leave the regular tetrahedron centered.
    # Only the fifth ball shifts the mean, in the opposite direction.
    offset = (1, -2, 3)
    corners = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    shift = (F(1, 4), F(-1, 8), F(1, 16))
    coords = [
        [a + float(b) for a, b in zip(offset, p, strict=True)]
        for p in [*corners, shift]
    ]
    net = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(coords, 'nm'), puw.quantity([1 / 16] * 4 + [3 / 16], 'nm')
    )
    query = DFNDQuery(probe_radius=1 / 16, connectivity_policy='shared_faces')
    raw = net.get_topography(query=query, backend='python', min_size=0)
    topo = _topography_from_dfnd_result(None, net, raw)
    (fid,) = [f.feature_id for f in topo.values() if f.feature_type != 'mouth']
    result = topo.get_feature_center_volume(fid, include_centroid=True)
    centroid = result['centroid']
    assert centroid['location'] == 'free'
    lo, hi = [puw.get_value(q, to_unit='nm') for q in centroid['interval']]
    ball = _pi(100) * _exact(F(4, 3) * F(1, 4) ** 3)
    root = _sqrt(F(2), 256)
    for t in [root.lower, root.upper]:
        omega = atan_dyadic(t / 5, 256) * _exact(2)
        total = _exact(F(8, 3)) - omega * _exact(F(4, 3) * F(1, 8) ** 3) - ball
        left, right = _bounds(result)
        assert left <= total.lower <= total.upper <= right
        for i in range(3):
            expected = _exact(offset[i]) - _exact(shift[i]) * ball / total
            assert F(lo[i]) <= expected.lower <= expected.upper <= F(hi[i])


def test_entire_enclosure_is_required_for_location():
    from topomt.dfnd.feature_volume import _centroid_bounds, _location

    topo = _result(1.4)
    data = topo.dfnd
    atlas = ProbeAtlas(
        data.network.atom_coords, data.network.atom_radii, data.dfn.query.probe_radius
    )
    result = topo.get_feature_center_volume('POC-1', include_centroid=True)
    box = tuple(
        zip(
            *(puw.get_value(q, to_unit='nm') for q in result['centroid']['interval']),
            strict=True,
        )
    )
    cid = result['component_id']
    assert _location(data, atlas, box, 3 - cid) == ('other_component', cid)
    origin = [F(x, atlas.scale) for x in atlas.xyz[0]]
    boundary = origin.copy()
    boundary[0] += F(atlas.radii[0], atlas.scale)
    assert _location(data, atlas, [(x, x) for x in boundary], cid) == ('blocked', None)
    broad = [(min(x, lo), max(x, hi)) for x, (lo, hi) in zip(origin, box, strict=True)]
    assert _location(data, atlas, broad, cid) == ('unresolved', None)
    assert _centroid_bounds((F(0), F(1)), [(F(0), F(0))] * 3) is None
    assert _centroid_bounds((F(1), F(1)), [(F(0), F(1))] * 3) is None
    assert _centroid_bounds((F(1, 10**20),) * 2, [(F(0), F(1, 10**21))] * 3) is None
