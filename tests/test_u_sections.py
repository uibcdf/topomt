"""Transverse escape may differ between arms of the same U-shaped passage."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import u_section_reference as ref
from devtools.benchlab import u_section_study as study
from devtools.benchlab.transverse_exits import section
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('name, count', [('original', 104), ('window', 100)])
def test_independent_u_geometry(name, count):
    source = ref.model(name)
    assert len(source.atoms) == count
    assert len(ref.path(source)) == 6
    cases = ref.targets(name, source)
    assert cases['bridge']['reachable'] == {'middle': []}
    assert cases['left_bevel']['present'] == ['right']
    assert cases['right_bevel']['present'] == ['left']
    for side in ('left', 'right'):
        assert cases[f'{side}_bevel']['reachable'] == {side: []}
    assert cases['z6']['together'] and not cases['z7.5']['together']
    if name == 'original':
        assert len(cases) == 7 and not cases['z6']['present']
        return
    assert len(cases) == 13
    assert cases['z6']['reachable'] == {'left': ['side'], 'right': ['side']}
    assert cases['z7.5']['reachable'] == {'left': [], 'right': ['side']}
    assert cases['onset_below']['present'] == []
    assert cases['onset_above']['reachable']['left'] == ['side']
    assert cases['split_below']['together']
    assert not cases['split_above']['together']
    assert cases['end_below']['present'] == ['side']
    assert cases['end_above']['present'] == []
    lower, upper = map(F, ref.thresholds(source)['shared_nm'])
    assert F('0.0165') < lower <= upper < F('0.0167')


def _box(x, radius):
    atom = Atom(0, point([x, 0, 0]), F(radius) - F(1, 8))
    box = Box(point([-1] * 3), point([1] * 3))
    return Model((atom,), F(1, 8), box, '0' * 64)


def test_two_windows_on_one_edge_can_share_a_section_component():
    cut = section(_box(1, F(1, 2)), {'center': point([0, 0, 0])}, (0, 0, 1))
    assert len(cut['pieces']) == 1
    right = [w for w in cut['boundary'] if w['edge'] == 1]
    assert len(right) == 2
    assert {w['piece'] for w in right} == {cut['stations']['center']}


def test_turning_inside_the_plane_can_bypass_an_obstacle():
    model = _box(0, F(1, 2))
    a, b = point([-0.75, 0, 0]), point([0.75, 0, 0])
    path = (a, point([-0.75, 0.75, 0]), point([0.75, 0.75, 0]), b)
    assert not segment_is_free(model, a, b)
    assert all(
        segment_is_free(model, u, v) for u, v in zip(path[:-1], path[1:], strict=True)
    )
    cut = section(model, {'left': a, 'right': b}, (0, 0, 1))
    assert cut['stations']['left'] == cut['stations']['right']
    assert {w['piece'] for w in cut['boundary']} == {cut['stations']['left']}


def test_strict_tangency_splits_a_cut_and_lifting_it_restores_access():
    source = _box(0, 1)
    for z, n in ((0, 4), (F(1, 2**32), 1)):
        stations = {
            str(i): point([x, y, z])
            for i, (x, y) in enumerate(
                [(-0.75, -0.75), (-0.75, 0.75), (0.75, 0.75), (0.75, -0.75)]
            )
        }
        cut = section(source, stations, (0, 0, 1))
        assert len(cut['pieces']) == len(set(cut['stations'].values())) == n


def test_reject_ambiguous_planes_and_unsupported_stations():
    source = _box(0, F(1, 2))
    for stations, normal in [
        ({}, (0, 0, 1)),
        ({'zero': point([0, 0, 0])}, (0, 0, 1)),
        ({'hull': point([1, 0, 0])}, (0, 0, 1)),
        ({'inside': point([0.75, 0, 0])}, (0, 0, 0)),
        ({'a': point([0.75, 0, 0]), 'b': point([-0.75, 0, 0.5])}, (0, 0, 1)),
    ]:
        with pytest.raises(ValueError):
            section(source, stations, normal)


@pytest.mark.parametrize('name', ref.CASES)
def test_all_bent_route_stations(name):
    model = ref.model(name)
    for key, test in ref.targets(name, model).items():
        cut = section(model, test['stations'], test['normal'])
        exits = {w['piece'] for w in cut['boundary']}
        assert bool(exits) == bool(test['present']), key
        for label, piece in cut['stations'].items():
            assert (piece in exits) == bool(test['reachable'][label]), key
        if 'together' in test:
            assert (len(set(cut['stations'].values())) == 1) == test['together'], key


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('name', ref.CASES)
def test_exits_are_owned_by_the_public_parent_and_the_correct_arm(name, backend):
    source = ref.model(name)
    row, credit = study.observe(source, ref.targets(name, source), backend)
    assert 'dfnd' in {x['context']['method'] for x in credit['references']}
    assert row['parent'] == 'channel'
    ids = {o['id'] for o in row['openings']}
    assert len(ids) == (2 if name == 'original' else 3)
    assert len({o['mouth'] for o in row['openings']} - {None}) == len(ids)
    cuts = row['cuts']
    left = cuts['left_bevel']['present']
    right = cuts['right_bevel']['present']
    assert left and right and left != right
    assert cuts['left_bevel']['reachable']['left'] == []
    assert cuts['right_bevel']['reachable']['right'] == []
    if name == 'window':
        (side,) = ids - set(left + right)
        assert cuts['z6']['reachable'] == {'left': [side], 'right': [side]}
        assert cuts['z7.5']['reachable'] == {'left': [], 'right': [side]}


def test_archived_sections_retain_every_witness_and_physical_outlet():
    path = ref.ROOT / 'devguide/evidence/dfnd_u_sections_v1.json.gz'
    assert (
        sha256(path.read_bytes()).hexdigest()
        == 'f35bdf22c87032e6e265fa2693fe08c0fe0852742f5fcb18e66b1e187cd6a702'
    )
    record = json.loads(gzip.decompress(path.read_bytes()))
    assert record['schema'] == 'topomt.benchlab.u-sections/1'
    assert record['protocol_sha256'] == ref.PROTOCOL
    assert record['parent_sha256'] == ref.RECEIPT
    assert set(record['cases']) == set(ref.CASES)
    for name, case in record['cases'].items():
        source = ref.model(name)
        physical = case['physical']
        measured = case['observed']
        labels = case['labels']
        assert source.digest == physical['model_sha256']
        assert physical['regions'] == 1
        assert set(case['scientific_attribution']) == {'rust', 'python'}
        assert physical['openings'] == len(labels) == len(measured['openings'])
        assert {
            name: measured['checked_ids'][p['opening']]
            for name, p in physical['locations'].items()
        } == labels
        assert measured['node_witnesses'] == (85 if name == 'original' else 89)
        targets = ref.targets(name, source)
        assert set(measured['cuts']) == set(targets)
        for key, cut in measured['cuts'].items():
            t = targets[key]
            assert cut['present'] == [labels[k] for k in t['present']]
            assert set(cut['present']) == {x['opening'] for x in cut['boundary']}
            assert cut['reachable'] == {
                s: [labels[k] for k in names] for s, names in t['reachable'].items()
            }
            for station, piece in cut['stations'].items():
                assert set(cut['reachable'][station]) == {
                    w['opening'] for w in cut['boundary'] if w['piece'] == piece
                }
