"""Guard the first five molecular profiles independently of the old adapter audit."""

import json
import math
from copy import deepcopy
from dataclasses import replace
from types import SimpleNamespace

import pytest

from devtools.benchlab import wet_feature_baseline as baseline
from devtools.benchlab.wet_readback import read_registry, transfer_errors
from topomt import get_topography, systems
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


@pytest.fixture(scope='module')
def panel():
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        result, _ = baseline.audit('python')
    return result


def test_first_panel_matches_frozen_profiles_and_checked_geometry(panel):
    assert panel == json.loads(baseline.ARCHIVE.read_text())
    rows = panel['profiles']
    assert [(r['case'], r['probe']['value']) for r in rows] == [
        ('regular_tetrahedron', 1.2),
        ('regular_tetrahedron', 1.4),
        ('regular_tetrahedron', 1.7),
        ('separated_gates', 1.0),
        ('separated_gates', 1.4),
    ]
    assert [r['reference']['opening_counts'] for r in rows] == [
        [4],
        [0],
        [],
        [1],
        [1, 1],
    ]
    for row in rows:
        assert row['probe']['unit'] == 'angstroms'
        assert row['coverage']['incidence'] == 'pass'
        assert row['coverage']['transfer'] == 'pass'
        assert row['coverage']['morphology'] != 'pass'
        assert not row['errors']
    open_cell, enclosed, dry, _, split = rows
    assert len(open_cell['public'][0]['openings']) == 4
    assert not open_cell['public'][0]['children']
    assert enclosed['public'][0]['max_depth_hops'] is None
    assert dry['public'] == [] and dry['native']['dry_cells'] == 1
    parents = [r for r in split['public'] if r['type'] == 'pocket']
    assert len(parents) == 2
    assert parents[0]['atoms'] == parents[1]['atoms'] == list(range(6))
    assert set(parents[0]['region_ids']).isdisjoint(parents[1]['region_ids'])
    assert all(len(r['children']) == 1 for r in parents)


def test_second_backend_replays_the_same_scientific_record(panel):
    if 'rust' not in available_dfnd_backends():
        pytest.skip('Rust companion unavailable')
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        replay, costs = baseline.audit('rust')
    assert replay == panel
    assert len(costs) == 5
    for row in costs:
        assert all(t >= 0 for t in row.values())
        assert row['query'] == pytest.approx(
            row['substrate'] + row['decomposition'] + row['dispatch_and_public']
        )


def test_reading_depends_only_on_documented_operations():
    # The stand-in deliberately exposes no DFND attachment or native records.
    class Reader:
        def to_records(self):
            return [dict(id='V', type='void', shape='concavity', dim=2)]

        def __getitem__(self, fid):
            return SimpleNamespace(source_id='C', atom_indices=[4, 5])

        def children_of(self, fid, as_feature_ids):
            return set()

        parents_of = children_of

        def get_feature_depth_profile(self, fid):
            return dict(
                component_key='C',
                result_key='R',
                status='enclosed',
                regions={9: {}},
                openings={},
                max_depth_hops=None,
            )

    (observed,) = read_registry(Reader())
    assert observed['region_ids'] == [9]
    assert observed['openings'] == []


@pytest.mark.parametrize(
    'damage',
    ['owners', 'parent', 'child', 'duplicate', 'missing', 'region', 'patch', 'status'],
)
def test_same_atom_sets_cannot_mask_a_transfer_error(panel, damage):
    row = deepcopy(panel['profiles'][-1])
    public = row['public']
    left, right = [p for p in public if p['type'] == 'pocket']
    if damage == 'owners':
        left['openings'], right['openings'] = right['openings'], left['openings']
    elif damage == 'parent':
        next(p for p in public if p['type'] == 'mouth')['parents'].clear()
    elif damage == 'child':
        left['children'].clear()
    elif damage == 'duplicate':
        public.append(deepcopy(left))
    elif damage == 'region':
        left['region_ids'] = right['region_ids']
    elif damage == 'patch':
        left['openings'][0]['patch_ids'] = right['openings'][0]['patch_ids']
    elif damage == 'status':
        left['status'] = 'enclosed'
    else:
        public.remove(right)
    assert transfer_errors(public, row['native'])
    assert row['reference'] == panel['profiles'][-1]['reference']
    assert row['native'] == panel['profiles'][-1]['native']


def test_same_partition_cannot_hide_an_incorrect_native_owner_or_model():
    pdb = systems['separated_gates']['separated_gates.pdb']
    checked = baseline.reference(pdb, 1.4)
    topo = get_topography(
        str(pdb),
        method='dfnd',
        probe_radius=puw.quantity(1.4, 'angstroms'),
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
        workers=1,
        backend='python',
    )
    data = getattr(topo, 'dfnd')
    model = checked.model
    with pytest.raises(ValueError, match='model'):
        baseline._check_model(
            data, replace(model, probe=math.nextafter(float(model.probe), math.inf))
        )

    graph = deepcopy(data.dfn.region_graph)
    first, second = graph['openings']
    first['component_id'], second['component_id'] = (
        second['component_id'],
        first['component_id'],
    )
    left, right = graph['components']
    left['opening_ids'], right['opening_ids'] = (
        right['opening_ids'],
        left['opening_ids'],
    )
    with pytest.raises(ValueError, match='ownership'):
        baseline._incidence(graph, checked)


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_policy_round_trip_requires_its_own_exact_reference(panel, backend):
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        replay, _ = baseline.audit(backend)
    for original, variant in zip(panel['profiles'], replay['profiles'], strict=True):
        assert original['witnesses'] == variant['witnesses']
        assert original['coverage'] == variant['coverage']
        for row, other in zip(original['public'], variant['public'], strict=True):
            for key in (
                'type',
                'atoms',
                'region_ids',
                'openings',
                'parents',
                'children',
            ):
                assert row.get(key) == other.get(key)
        assert (
            original['reference']['opening_counts']
            == variant['reference']['opening_counts']
        )
        a, b = original['reference'], variant['reference']
        assert a['probe']['unit'] == b['probe']['unit'] == 'nm'
        assert a['atoms'] == b['atoms']
        if original['probe']['value'] in (1.4, 1.7):
            assert math.nextafter(a['probe']['value'], math.inf) == b['probe']['value']
            assert a['model_sha256'] != b['model_sha256']
            assert original['native']['result_key'] != variant['native']['result_key']
        else:
            assert original == variant


def test_changed_source(tmp_path):
    altered = tmp_path / 'separated_gates.pdb'
    altered.write_text('END\n')
    with pytest.raises(ValueError, match='digest'):
        baseline.reference(altered, 1.4)


def test_first_disagreement_stops_and_preserves_separate_evidence(monkeypatch):
    def reject(*args):
        raise ValueError('deliberately mismatched opening')

    monkeypatch.setattr(baseline, '_incidence', reject)
    report, _ = baseline.audit('python')
    (failed,) = report['profiles']
    assert failed['reference']['opening_counts'] == [4]
    assert failed['public'] and failed['native']['components']
    assert failed['coverage']['incidence'] == 'discrepancy'
    assert failed['coverage']['transfer'] == 'pass'
    assert failed['errors'] == ['deliberately mismatched opening']


def test_complete_panel_counts_each_case_and_probe_once():
    """Reconcile all published profiles, excluding supplementary filter queries."""
    import gzip

    from devtools.benchlab import (
        wet_shell_baseline,
        wet_wall_baseline,
        wet_window_baseline,
        wet_y_baseline,
    )

    def read(path):
        return json.loads(gzip.decompress(path.read_bytes()))

    molecular = json.loads(baseline.ARCHIVE.read_bytes())['profiles']
    molecular.extend(read(wet_shell_baseline.ARCHIVE).values())
    molecular.extend(read(wet_y_baseline.ARCHIVE)['profiles'])
    for case in wet_wall_baseline.CASES:
        molecular.extend(read(wet_wall_baseline.archive(case))['profiles'])
    adapter = []
    for state in ('straight', 'offset'):
        adapter.extend(read(wet_window_baseline.archive(state))['profiles'])
    for group, profiles, n_systems in ((molecular, 15, 9), (adapter, 6, 2)):
        keys = {(r['case'], r['probe']['value']) for r in group}
        assert len(keys) == len(group) == profiles
        assert len({case for case, _ in keys}) == n_systems
    rows = molecular + adapter
    for row in rows:
        assert row['probe']['unit'] == 'angstroms'
        assert not row['errors']
        assert row['coverage']['incidence'] == row['coverage']['transfer'] == 'pass'
        parents = [p for p in row['public'] if p['type'] != 'mouth']
        assert row['coverage']['morphology'] == (
            'pending' if parents else 'not applicable'
        )
        assert not transfer_errors(row['public'], row['native'])
        assert (
            sorted(len(p['openings']) for p in parents)
            == row['reference']['opening_counts']
        )
    assert sum(len(r['reference']['opening_counts']) for r in rows) == 57
    assert sum(sum(r['reference']['opening_counts']) for r in rows) == 132
    assert sum(p['type'] == 'mouth' for r in rows for p in r['public']) == 78
    assert (
        sum(r.get('passage_checks', {}).get('region_mouth_pairs', 0) for r in rows)
        == 24199
    )
