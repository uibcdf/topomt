"""Keep the three physical exits separate from additional one-mouth pockets."""

import gzip
import json
from copy import deepcopy

import pytest

import topomt as tpm
from devtools.benchlab import wet_y_baseline as study
from devtools.benchlab.wet_feature_baseline import _check_model, _native
from devtools.benchlab.wet_readback import read_registry, transfer_errors
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


@pytest.fixture(scope='module', params=[1.4, 2.4])
def case(request):
    radius = request.param
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        source, model = study.receive(radius)
        rows = json.loads(gzip.decompress(study.ARCHIVE.read_bytes()))['profiles']
        (saved,) = [r for r in rows if r['probe']['value'] == radius]
        assert saved['reference']['model_sha256'] == model.digest
        assert saved['reference']['certificate_sha256'] == source['certificate_sha256']
        assert saved['witnesses'] == source['checked_native_witnesses']
        assert not saved['errors']
        assert saved['coverage']['morphology'] == 'pending'
        live = []
        for backend in available_dfnd_backends():
            topo = tpm.get_topography(
                str(tpm.demo['synthetic']['branched_tube_y.pdb']),
                method='dfnd',
                probe_radius=puw.quantity(radius, 'angstroms'),
                connectivity_policy='shared_faces',
                dry_adjacency='positive_area',
                min_size=0,
                workers=1,
                backend=backend,
            )
            live.append((read_registry(topo), getattr(topo, 'dfnd')))
        return radius, model, source, saved, live


def test_arm_ownership_and_all_passages(case):
    radius, model, source, saved, live = case
    arms = saved['arms']
    assert set(arms) == {'west', 'north', 'east'}
    for name, arm in arms.items():
        assert arm['boundary_patch_id'] == source['anchors'][name]['boundary_patch_id']
    (channel,) = [r for r in saved['public'] if r['type'] == 'channel']
    pockets = [r for r in saved['public'] if r['type'] == 'pocket']
    assert len(pockets) == (6 if radius == 1.4 else 0)
    assert all(len(p['children']) == 1 for p in pockets)
    assert {a['mouth_id'] for a in arms.values()} == set(channel['children'])
    assert len(channel['children']) == 3
    assert live
    for public, data in live:
        _check_model(data, model)
        native = _native(data)
        assert native == saved['native']
        assert not transfer_errors(public, native)
        graph = data.dfn.region_graph
        assert study.check_passage(public, graph, model) == saved['passage_checks']
        assert study.match_arms(public, saved['boundary_by_patch'], source) == arms
        expected = deepcopy(saved['public'])
        for record in expected:
            for region in record.get('passage', {}).get('regions', []):
                for route in region['mouths'].values():
                    q = route['first_exit_probability']
                    route['first_exit_probability'] = pytest.approx(q, abs=1e-11, rel=0)
        assert public == expected


def test_wrong_patch_cannot_pass_on_counts(case):
    _, _, source, saved, _ = case
    damaged = deepcopy(saved['boundary_by_patch'])
    first = saved['arms']['north']['boundary_patch_id']
    i = next(k for k, v in damaged.items() if v == first)
    damaged[i] = saved['arms']['east']['boundary_patch_id']
    with pytest.raises(ValueError):
        study.match_arms(saved['public'], damaged, source)


def test_swapping_complete_arms_with_frozen_labels_fails(case):
    _, _, source, saved, _ = case
    swapped = deepcopy(source)
    ends = swapped['anchors']
    ends['east'], ends['west'] = ends['west'], ends['east']
    with pytest.raises(ValueError, match='axis'):
        study.match_arms(saved['public'], saved['boundary_by_patch'], swapped)


def test_shortest_path_and_likeliest_exit_answer_different_questions(case):
    radius, _, _, saved, _ = case
    channel = next(r for r in saved['public'] if r['type'] == 'channel')
    regions = channel['passage']['regions']
    mismatches = []
    ties = 0
    for region in regions:
        routes = region['mouths']
        ranking = sorted(routes, key=lambda m: routes[m]['distance_hops'])
        if routes[ranking[0]]['distance_hops'] == routes[ranking[1]]['distance_hops']:
            ties += 1
            continue
        best = max(routes, key=lambda m: routes[m]['first_exit_probability'])
        if ranking[0] != best:
            mismatches.append(region['id'])
    assert (len(regions), ties, len(mismatches)) == (
        (112, 5, 12) if radius == 1.4 else (85, 3, 5)
    )
    if radius == 1.4:
        assert 83 in mismatches
        routes = next(r['mouths'] for r in regions if r['id'] == 83)
        for name, hops, probability in (
            ('north', 9, 0.35413),
            ('west', 10, 0.41834),
            ('east', 19, 0.22753),
        ):
            route = routes[saved['arms'][name]['mouth_id']]
            assert route['distance_hops'] == hops
            assert route['first_exit_probability'] == pytest.approx(
                probability, abs=0.000005
            )


@pytest.mark.parametrize('fault', ['pocket', 'distance', 'probability', 'carrier'])
def test_bad_passage_does_not_pass_even_when_parent_links_survive(case, fault):
    _, model, _, saved, live = case
    public = deepcopy(saved['public'])
    channel = next(r for r in public if r['type'] == 'channel')
    field = channel['passage']
    first = field['regions'][0]
    if fault == 'pocket':
        foreign = next(
            (r['children'][0] for r in public if r['type'] == 'pocket'), 'unknown'
        )
        field['mouths'][foreign] = field['mouths'].pop(channel['children'][0])
    elif fault == 'distance':
        first['mouths'][channel['children'][0]]['distance_hops'] += 1
    elif fault == 'carrier':
        first['tetrahedron_id'] += 1
    else:
        a, b, _ = first['mouths'].values()
        a['first_exit_probability'] += 0.001
        b['first_exit_probability'] -= 0.001
    assert not transfer_errors(public, saved['native'])
    with pytest.raises(ValueError):
        study.check_passage(public, live[0][1].dfn.region_graph, model)
