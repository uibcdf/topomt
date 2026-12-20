"""Verify the paired connector and the four-arm crossing at common sections."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import junction_corridor as study
from topomt.dfnd import available_dfnd_backends


def _saved():
    raw = (study.CASE / 'corridor_observations_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        '9e492e5a6ee1d084f80b5f29f277c6a797758222b125af4bd0fa550dcb557cdf'
    )
    data = json.loads(gzip.decompress(raw))
    assert data['protocol_sha256'] == study.PROTOCOL
    assert data['graph_sha256'] == study.GRAPH_SHA
    return data['cases']


@pytest.mark.parametrize('case', study.CASES)
def test_reference_boxes_distinguish_a_connector_from_a_crossing(case):
    targets, connector = study.reference_boxes(case)
    assert all(
        hi[0] - lo[0] == F(1, 4)
        for lo, hi in ((box.lower, box.upper) for box in targets)
    )
    if case == 'paired_channel_junctions':
        assert len(targets) == 2
        assert connector.lower == (F(-1, 8),) * 3
        assert connector.upper == (F(1, 8),) * 3
        assert targets[0].upper[0] == connector.lower[0]
        assert targets[1].lower[0] == connector.upper[0]
    else:
        assert len(targets) == 1 and connector is None


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case', study.CASES)
def test_both_backends_reproduce_the_corridor_assignment(case, backend):
    model, _, _ = study.atomic_fixture(case)
    data, graph, _, baseline = study.junction.native(model, backend)
    saved = _saved()[case]
    assert baseline == saved['prediction']
    assert study.score(case, model, data, graph, baseline) == saved['score']


def test_volume_discriminates_cuts_with_identical_terminal_incidence():
    records = _saved()
    paired = records['paired_channel_junctions']
    cross = records['four_arm_crossing']
    assert paired['physical']['planes']['0']['parts'] == [[]]
    assert cross['physical']['planes']['0']['parts'] == [['north', 'south']]
    rows = paired['score']['candidates']
    ascending = rows['ascending_ties']
    descending = rows['descending_ties']
    assert ascending['degrees'] == descending['degrees'] == [3, 3]
    assert ascending['pooled'] == descending['pooled']
    for field in (
        'matched_reference',
        'arms',
        'witness_mean_error_A',
        'contains_center',
    ):
        assert [p[field] for p in ascending['individual']] == [
            p[field] for p in descending['individual']
        ]
    outer = ascending['connector']
    inner = descending['connector']
    assert F(outer['missed_A3'][1]) < F(1, 10**6) < F(inner['missed_A3'][0])
    assert F(outer['excess_A3'][0]) > F(inner['excess_A3'][1])
    merged = rows['width_4']
    assert merged['degrees'] == [4]
    assert merged['individual'][0]['matched_reference'] is None
    assert F(merged['connector']['within_bridge_A3'][1]) == 0
    assert F(merged['connector']['within_junctions_A3'][0]) > F(2)
    assert cross['score']['connector_volume_A3'] is None
