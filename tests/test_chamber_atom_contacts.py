"""Test the three atom roles on a chamber whose cut can split a wet node."""

import gzip
import json
import pickle
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab.exposed_walls import integrate
from devtools.benchlab.motif_qualification import _capture, _state
from devtools.benchlab.tube_core_fields import fixture
from devtools.benchlab.two_chamber_tube import CASE
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.geometry import point_is_free
from tests.test_feature_atom_contacts import _check_locations, _exact_witnesses
from tests.test_feature_opening_areas import _bounds, _overlap, _sum
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


@pytest.fixture(scope='module')
def reference():
    # Independent whole-hull triangle flux. Reflection splits each central
    # sphere equally. The terminal spheres stop short of the median plane.
    model = fixture(0.215, 'original')
    assert all(
        a.radius + model.probe < abs(a.center[0]) for a in model.atoms if a.center[0]
    )
    return integrate(model.with_center_hull())[0]['walls']


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case', ['original', 'buried'])
def test_chamber_walls_partition_each_atom_and_preserve_the_graph(
    case, backend, reference
):
    model = fixture(0.215, case)
    topo, raw, (parent,), _ = _capture(model, backend)
    state = _state(topo, raw)
    children = topo.register_axial_chambers(parent.feature_id, backend=backend)
    parent_row = topo.get_feature_atom_contacts(parent.feature_id)
    assert 'part_of' not in parent_row
    results = []
    for fid in children:
        row = topo.get_feature_atom_contacts(fid)
        areas = topo.get_feature_wall_areas(fid)
        (relation,) = topo.get_part_of_relations(fid)
        assert relation == row['part_of'] == areas['part_of']
        assert row['feature_id'] == areas['feature_id'] == fid
        assert row['feature_type'] == areas['feature_type'] == 'chamber'
        for field in ('component_key', 'component_id', 'mesh_key', 'result_key'):
            assert row[field] == areas[field] == parent_row[field]
        assert row['regions'].keys() == areas['regions'].keys()
        sign = -1 if F(relation.core_witness_nm[0]) < 0 else 1
        expected = list(range(8)) if sign == -1 else list(range(4, 12))
        assert row['contactable_atom_indices'] == row['wall_atom_indices'] == expected
        assert sorted(areas['atoms']) == expected
        assert topo[fid].atom_indices is None
        carriers = set()
        for rid, part in row['regions'].items():
            witness = point(list(map(F, part['witness_nm'])))
            assert sign * witness[0] > 0 and point_is_free(model, witness)
            assert part['atom_indices'] == parent_row['regions'][rid]['atom_indices']
            carriers.update(part['atom_indices'])
            for hit in part['atoms'].values():
                assert sign * F(hit['approach_nm'][0]) >= 0
                for p in hit['chord_nm'] or [hit['limit_nm']]:
                    assert sign * F(p[0]) >= 0
        assert row['support_atom_indices'] == sorted(carriers)
        if case == 'buried':
            assert carriers - set(expected) and set(expected) - carriers
            assert all(row['atoms'][i]['kind'] == 'excluded' for i in range(12, 16))
        _exact_witnesses(model, row)
        _check_locations(topo, row)
        for atom in model.atoms:
            i = atom.source_id
            record = row['atoms'][i]
            if i not in expected:
                assert record['kind'] == 'excluded'
                assert _bounds(record['wall']) == _bounds(record['contact']) == (0, 0)
                continue
            assert record['kind'] == 'patch'
            scale = (atom.radius / (atom.radius + model.probe)) ** 2
            share = F(1, 2) if atom.center[0] == 0 else F(1)
            for surface, factor in (('wall', share), ('contact', share * scale)):
                _overlap(
                    _bounds(record[surface]),
                    _bounds(areas['atoms'][i][surface]),
                    (reference[i].lower * factor, reference[i].upper * factor),
                )
        results.append(row)
    left, right = (set(row['regions']) for row in results)
    assert left | right == set(parent_row['regions'])
    assert len(left & right) == (1 if case == 'buried' else 0)
    for surface in ('wall', 'contact'):
        _overlap(
            _bounds(parent_row[surface]), _sum(_bounds(r[surface]) for r in results)
        )
        for rid, part in parent_row['regions'].items():
            _overlap(
                _bounds(part[surface]),
                _sum(
                    _bounds(r['regions'][rid][surface])
                    for r in results
                    if rid in r['regions']
                ),
            )
    assert _state(topo, raw) == state


def test_source_indices_and_clipped_support_survive_reload_and_rename(monkeypatch):
    from topomt import _ackredit

    model = fixture(0.215, 'buried')
    model = replace(model, atoms=model.atoms[::-1])
    topo, _, (parent,), _ = _capture(model, 'python')
    a, _ = topo.register_axial_chambers(parent.feature_id)
    original = topo.get_feature_atom_contacts(a)
    saved = pickle.loads(pickle.dumps(topo.copy(deep=False)))
    saved.rename_feature(parent.feature_id, 'channel')
    saved.rename_feature(a, 'room')
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        row = saved.get_feature_atom_contacts('room')
    assert row['part_of'].parent_id == 'channel'
    assert row['part_of'].child_support == original['part_of'].child_support
    assert row['source_attribution'] == saved.dfnd.attribution
    assert row['scientific_attribution']['status'] == 'unavailable'
    assert row['support_atom_indices'] == original['support_atom_indices']
    assert row['wall_atom_indices'] == original['wall_atom_indices']
    assert row['wall_atom_indices'] == (
        list(range(8))
        if F(row['part_of'].core_witness_nm[0]) < 0
        else list(range(4, 12))
    )
    _exact_witnesses(model, row)
    _check_locations(saved, row)
    _overlap(_bounds(row['wall']), _bounds(original['wall']))
    saved.remove_feature('room')
    with pytest.raises(ValueError, match='not in the topography'):
        saved.get_feature_atom_contacts('room')


def test_chamber_wall_rejects_retargeted_capture_probe_or_plane():
    model = fixture(0.215, 'original')
    topo, _, (parent,), _ = _capture(model, 'python')
    a, _ = topo.register_axial_chambers(parent.feature_id)
    data = topo.dfnd
    other, *_ = _capture(model, 'python')
    for different in (
        other.dfnd,
        data.at_probe(puw.quantity(0.214, 'nm'), backend='python'),
    ):
        topo.dfnd = different
        with pytest.raises(ValueError, match='support|capture|parent'):
            topo.get_feature_atom_contacts(a)
    topo.dfnd = data
    topo._part_of[a] = replace(topo._part_of[a], side='positive')
    with pytest.raises(ValueError, match='support'):
        topo.get_feature_wall_areas(a)


def test_off_center_throat_uses_the_certified_plane_and_both_local_references():
    from devtools.benchlab.chamber_atom_roles import study

    result = study('offset')
    assert result['cut_x_nm'] == '1/32'
    left, right = result['chambers']
    assert left['wall_nm2'][0] > right['wall_nm2'][1]
    assert left['contact_nm2'][0] > right['contact_nm2'][1]
    assert left['wall_atom_indices'] == list(range(8))
    assert right['wall_atom_indices'] == list(range(4, 12))
    for i in range(4, 8):
        assert left['atoms'][i]['wall_nm2'][0] > right['atoms'][i]['wall_nm2'][1]
    frozen = (CASE / 'chamber_atom_roles_v1.json.gz').read_bytes()
    assert (
        sha256(frozen).hexdigest()
        == 'cfd7ca9634967dadc059c3d6dba92580501149a4314cfd178075571f0e1b83bf'
    )
    original, buried, offset = json.loads(gzip.decompress(frozen))['cases']
    for a, b, c, live in zip(
        original['chambers'],
        buried['chambers'],
        offset['chambers'],
        result['chambers'],
        strict=True,
    ):
        assert a['support_atom_indices'] != b['support_atom_indices']
        assert a['wall_atom_indices'] == b['wall_atom_indices']
        for key in ('wall_nm2', 'contact_nm2'):
            _overlap(tuple(a[key]), tuple(b[key]))
            _overlap(tuple(c[key]), tuple(live[key]))


def test_chamber_queries_preserve_capture_and_credit_each_completed_request():
    ackredit = pytest.importorskip('ackredit')
    topo, _, (parent,), _ = _capture(fixture(0.215, 'original'), 'python')
    child, _ = topo.register_axial_chambers(parent.feature_id)
    with ackredit.session('chamber-atom-roles'):
        for query in (topo.get_feature_atom_contacts, topo.get_feature_wall_areas):
            row = query(child)
            assert row['source_attribution'] == topo.dfnd.attribution
            assert {
                r['context']['method']
                for r in row['scientific_attribution']['references']
            } == {'component_analysis'}
