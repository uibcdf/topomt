"""Check a supplied nonvertical separator against physical connectivity."""

import gzip
import json

import pytest

from devtools.benchlab import inclined_overhang as study
from devtools.benchlab.surface_pass import _read
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_wall_lean_changes_the_presence_of_a_reclosure(backend):
    reference = study.read_reference()
    row = study.observe(reference, backend=backend)
    assert len(row['reclosing']['closures']) == 1
    assert row['overlapping']['closures'] == []
    for result in row.values():
        assert [s['connected'] for s in result['registered']] == [
            False,
            True,
            True,
            True,
            True,
        ]
        early = result['diagnostic'][0]
        assert early['height_nm'] == '75/256'
        assert early['gap_pieces'] == [early['endpoint_pieces'][0]]
        assert early['through_gap_indices'] == []
        assert not early['connected']
    assert not row['reclosing']['diagnostic'][1]['connected']
    assert row['overlapping']['diagnostic'][1]['connected']
    assert all(
        result['capped_at_third_height']['connected']
        for result in reference['models'].values()
    )


def test_inclined_wall_replays_the_reference_and_keeps_the_failed_prediction():
    ref = study.read_reference()
    assert ref == study.reference()
    gentle = ref['models']['reclosing']
    assert not gentle['planned_slice_states'][2]
    assert gentle['slabs'][2]['connected']
    raw = _read(
        'inclined_overhang_observations_v1.json.gz',
        '52098d4e915e4f5a8f1d878ec52eca057cae08b7c7a8a26c365aa3d36e74b745',
    )
    saved = json.loads(gzip.decompress(raw))
    assert not saved['overlapping']['native_bands'][1]['connected']
    assert saved['overlapping']['native_bands'][1]['gap_pieces']
