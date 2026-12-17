"""Check all six wall profiles without requiring shared power-cell files."""

import gzip
import json
from copy import deepcopy
from fractions import Fraction

import pytest

from devtools.benchlab import wet_wall_baseline as study
from devtools.benchlab.local_exit_reference import CASES, GROOVE, TUBE, model_for
from devtools.benchlab.wet_feature_baseline import _native, _read_molecular
from devtools.benchlab.wet_passage import check_passage
from devtools.benchlab.wet_readback import transfer_errors
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


@pytest.fixture(scope='module', params=CASES)
def profiles(request):
    case = request.param
    record = json.loads(gzip.decompress(study.archive(case).read_bytes()))
    assert record['case'] == case
    assert record['query']['dry_adjacency'] == 'positive_area'
    assert record['query']['connectivity_policy'] == 'shared_faces'
    rows = record['profiles']
    assert [r['probe']['value'] for r in rows] == {
        TUBE: [1.2, 1.4],
        GROOVE: [1.4, 2.2],
    }.get(case, [0.4])
    return rows


@pytest.mark.parametrize('radius', [1.2, 1.4])
def test_tube_requires_its_own_received_model(radius):
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        _, _, received = study.receive(TUBE, radius)
    survey = model_for(TUBE, radius)
    assert received.digest != survey.digest
    assert received.probe == survey.probe
    for current, old in zip(received.atoms, survey.atoms, strict=True):
        assert (current.source_id, current.center) == (old.source_id, old.center)
        assert current.radius - old.radius == Fraction(1, 2**55)
    with pytest.raises(ValueError, match='molecular model'):
        study.check_identity(TUBE, radius, survey)


def test_public_replay_and_all_physical_openings(profiles):
    for row in profiles:
        case, radius = row['case'], row['probe']['value']
        expected = {
            TUBE: ('channel', 2, 2),
            GROOVE: ('pocket', 1, 1),
            CASES[2]: ('percolating', 49, 0),
            CASES[3]: ('channel', 49, 49),
        }
        family, n_exits, n_mouths = expected[case]
        assert row['errors'] == []
        assert row['coverage']['incidence'] == row['coverage']['transfer'] == 'pass'
        assert row['coverage']['local_escape'] == 'pass'
        assert row['coverage']['public_local_escape'] == 'unavailable'
        assert row['coverage']['morphology'] == 'pending'
        assert row['reference']['opening_counts'] == [n_exits]
        (parent,) = [p for p in row['public'] if p['type'] != 'mouth']
        assert parent['type'] == family
        assert len(parent['openings']) == len(row['matches']) == n_exits
        assert len(parent['children']) == n_mouths
        assert len({m['boundary_patch_id'] for m in row['matches']}) == n_exits
        assert {m['mouth_id'] for m in row['matches']} == (
            set(parent['children']) or {None}
        )
        assert len(row['wall']['stations']) == 7
        assert all(len(s['rays']) == 12 for s in row['wall']['stations'])
        if case == TUBE:
            assert row['reference']['local']['wall_cover']['facets'] == 31
            assert row['wall']['changed_distance_bounds'] == 84
            assert all(s['local_exit'] == 'ruled_out' for s in row['wall']['stations'])
        else:
            assert all(s['local_exit'] == 'proved' for s in row['wall']['stations'])
            assert len({s['exit_opening_id'] for s in row['wall']['stations']}) == 1
            assert row['wall']['changed_distance_bounds'] == 0
        with puw.context(standard_units=['nm', 'ps', 'radians']):
            system, selection, model = study.receive(case, radius)
            assert row['reference']['model_sha256'] == model.digest
            for backend in available_dfnd_backends():
                topo, public, _ = _read_molecular(
                    system, selection, radius, backend, model
                )
                data = getattr(topo, 'dfnd')
                assert _native(data) == row['native']
                assert not transfer_errors(public, row['native'])
                assert (
                    study.match(
                        public,
                        row['assignment'],
                        row['reference']['local'],
                        row['wall'],
                    )
                    == row['matches']
                )
                expected_public = deepcopy(row['public'])
                if family == 'channel':
                    assert (
                        check_passage(public, data.dfn.region_graph, model, n_mouths)
                        == row['passage_checks']
                    )
                    for record in expected_public:
                        for region in record.get('passage', {}).get('regions', []):
                            for route in region['mouths'].values():
                                q = route['first_exit_probability']
                                route['first_exit_probability'] = pytest.approx(
                                    q, rel=0, abs=1e-11
                                )
                assert public == expected_public


@pytest.mark.parametrize('fault', ['patch', 'station', 'exit', 'witness'])
def test_wrong_exit_or_owner_cannot_pass_by_counts(profiles, fault):
    row = deepcopy(profiles[0])
    local = row['reference']['local']
    wall = row['wall']
    if fault == 'patch':
        ids = row['assignment']['patches']
        ids[next(iter(ids))] = 'unrelated'
    elif fault == 'station':
        wall['stations'][0]['region_ids'] = [-1]
    elif fault == 'exit':
        wall['stations'][0]['exit_opening_id'] = -1
    else:
        wall['openings'][0]['witness_nm'] = ['0', '0', '0']
    with pytest.raises(ValueError):
        study.match(row['public'], row['assignment'], local, wall)


def test_lattice_exits_cannot_be_permuted_between_valid_witnesses():
    record = json.loads(gzip.decompress(study.archive(CASES[2]).read_bytes()))
    row = record['profiles'][0]
    a, b = row['wall']['openings'][:2]
    for key in ('reference_witness', 'witness_nm'):
        a[key], b[key] = b[key], a[key]
    with pytest.raises(ValueError):
        study.match(
            row['public'], row['assignment'], row['reference']['local'], row['wall']
        )


@pytest.mark.parametrize('variant', ['perfect', 'jittered'])
def test_vertical_exit_matches_the_shared_area_and_walk(variant):
    case = f'pathological_{variant}_cube'
    (row,) = json.loads(gzip.decompress(study.archive(case).read_bytes()))['profiles']
    folder = study.STUDIES / 'pathological_jittered_cube'
    areas = json.loads(
        gzip.decompress((folder / f'lattice_{variant}_04_v1.json.gz').read_bytes())
    )
    source = areas['source']
    assert source['model'] == row['reference']['model_sha256']
    (parent,) = [p for p in row['public'] if p['type'] != 'mouth']
    assert parent['id'] == source['parent']
    shared = source['openings']['shared']
    (opening,) = [o for o in parent['openings'] if o['id'] == shared['id']]
    assert opening['patch_ids'] == shared['patches']
    assert opening['mouth_id'] == shared['mouth']
    assert {s['exit_opening_id'] for s in row['wall']['stations']} == {shared['id']}
    # Even the lower bound on the area fraction exceeds 97 percent.
    area = areas['openings']['shared']['total']
    assert Fraction(area[0]) / Fraction(areas['hull'][1]) > Fraction(97, 100)
    if variant == 'perfect':
        assert opening['mouth_id'] is None
        return
    routes = {v['id']: v['mouths'] for v in parent['passage']['regions']}
    probabilities = []
    for station in row['wall']['stations']:
        (rid,) = station['region_ids']
        choices = routes[rid]
        q = choices[shared['mouth']]['first_exit_probability']
        assert all(
            q > r['first_exit_probability']
            for m, r in choices.items()
            if m != shared['mouth']
        )
        probabilities.append(q)
    assert len({tuple(s['region_ids']) for s in row['wall']['stations']}) == 6
    assert probabilities == pytest.approx(
        [0.182315, 0.200162, 0.216667, 0.285027, 0.285027, 0.293463, 0.493930],
        abs=0.0000005,
        rel=0,
    )


def test_received_tube_rechecks_its_complete_certificate():
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        _, _, model = study.receive(TUBE, 1.4)
        checked = study._verify(TUBE, 1.4, model, None)
        local = study._local_reference(TUBE, 1.4, checked)
    saved = json.loads(gzip.decompress(study.archive(TUBE).read_bytes()))['profiles'][1]
    assert local == saved['reference']['local']
    assert (
        checked.result['certificate_sha256'] == saved['reference']['certificate_sha256']
    )
