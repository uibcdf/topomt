"""Guard binding and scope in the experimental parent-shape reader."""

import gzip
import json

import pytest

import topomt as tpm
from devtools.benchlab import well_collar as wells
from devtools.benchlab.bent_course_recovery import _receive
from devtools.benchlab.catalog_topology import STUDIES
from devtools.benchlab.parent_shape_observations import (
    _bundle,
    read_parent_observations,
)


def test_a_display_id_alone_cannot_bind_shape_observations():
    topo = tpm.Topography()
    parent = topo.add_new_feature('pocket')
    with pytest.raises(ValueError, match='captured probe-center region'):
        read_parent_observations(topo, parent, {})


def test_a_read_returns_detached_evidence_and_rejects_a_different_mouth():
    model = wells.fixture('uniform')
    topo, _, _, component, _ = _receive(wells.build_network(model), model)
    (opening,) = component['opening_ids']
    (parent,) = topo.get_features(by='type', value='pocket')
    (mouth,) = topo.get_features(by='type', value='mouth')
    evidence = _bundle(
        topo,
        {'parent': parent.feature_id, 'mouth': mouth.feature_id},
        opening,
        dict(
            routes={},
            summary='unresolved',
            observations=[{'shape': None}],
            access=None,
            policy={},
        ),
    )
    returned = read_parent_observations(topo, parent.feature_id, evidence)
    returned['observations'][0]['shape'] = 'local edit'
    assert read_parent_observations(topo, parent.feature_id, evidence)[
        'observations'
    ] == [{'shape': None}]
    evidence['mouth_support']['key'] = evidence['parent_support']['key']
    with pytest.raises(ValueError, match='different captured opening'):
        read_parent_observations(topo, parent.feature_id, evidence)


def _load():
    path = STUDIES / 'wet_morphology_controls' / 'parent_shape_observations_v1.json.gz'
    with gzip.open(path, 'rt') as stream:
        return json.load(stream)


def test_stepped_floor_keeps_both_local_shapes_and_unresolved_gaps():
    records = _load()
    rows = {r['case']: r for r in records['cases']}
    stepped = rows['stepped_floor']
    assert stepped['parent_type'] == 'pocket'
    assert stepped['summary'] == 'mixed'
    assert {row['shape'] for row in stepped['observations']} == {
        'groove_candidate',
        'cleft_candidate',
        None,
    }
    transition = rows['transition']
    assert transition['summary'] == 'unresolved'
    assert all(row['shape'] is None for row in transition['observations'])


def test_route_clearance_and_escape_keep_their_own_support():
    rows = {r['case']: r for r in _load()['cases']}
    folded = rows['folded_corner']
    assert folded['observations'][0]['state'] == 'unresolved'
    assert folded['observations'][0]['width_nm'] is None
    assert folded['routes']['retained_course']['endpoint_opening_ids'] == [[], []]
    roof = rows['covered_groove']
    assert roof['observations'][0]['location']['kind'] == 'station'
    assert roof['observations'][0]['shape'] is None
    assert roof['access']['direct_up'] is False
    assert roof['routes']['detour']['endpoint_opening_ids'] == [[], [roof['opening']]]


def test_snapshot_provenance_and_rejection_guards_were_exercised():
    receipt = _load()
    assert all(
        r['roundtrip_preserved'] and r['rename_preserved'] for r in receipt['cases']
    )
    assert receipt['alias_guards'] == {
        'different_capture_same_result': True,
        'same_capture_different_probe': True,
    }
