"""Separate geometric capacity maxima from graph-depth plateaus."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import tube_core_fields as study
from topomt.dfnd import available_dfnd_backends


def _frozen():
    raw = (study.tube.CASE / 'core_fields_observations_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        'c9679f1bdb5f5b5545bc4b22afd486825339a86506e265ccca580173e39b29b6'
    )
    record = json.loads(gzip.decompress(raw))
    assert (
        record['input_sha256'] == study.INPUT
        and record['protocol_sha256'] == study.PLAN
    )
    return record


def test_five_node_capacity_and_depth_are_distinct_in_either_order():
    forward = study.five_node(False)
    backward = study.five_node(True)
    assert forward == backward
    assert forward['capacity_peaks'] == ['left', 'right']
    assert forward['depth_peaks'] == ['throat']
    assert forward['depths']['throat'] == 2


def test_buried_variant_keeps_the_hull_and_peak_bound():
    original = study.fixture(0.215, 'original')
    altered = study.fixture(0.215, 'buried')
    assert altered.domain == original.domain and len(altered.atoms) == 16
    proof = study.analytic_reference()
    assert proof['buried_containment'] == {12: 7, 13: 4, 14: 6, 15: 5}
    lo, hi = map(F, proof['peak_clearance_nm'])
    assert F('0.308') < lo <= hi < F('0.309')
    assert hi - lo < F(1, 10**10)


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('mesh', study.CASES)
def test_capacity_and_depth_observations_replay_on_both_meshes(mesh, backend):
    frozen = _frozen()
    saved = frozen['cases'][mesh]
    observed = study.predict(mesh, backend)
    scored = study.score(mesh, backend, observed, frozen['reference'])
    lo, hi = map(F, scored['total_volume_A3'])
    ref_lo, ref_hi = map(F, saved['score']['total_volume_A3'])
    assert max(lo, ref_lo) <= min(hi, ref_hi)
    # A different Qhull subdivision of a tied cell can change region IDs
    # and depth. Check the invariants of depth on the mesh actually built.
    (parent,) = observed['fixed_depth'].values()
    throat = scored['samples'][-1]['anchors']['throat']
    assert throat['depth_hops'] == sorted(
        {parent['depths'][i] for i in throat['region_ids']}
    )
    tree = observed['tree']
    first_cut = tree['intervals'][0]
    assert len(first_cut['regions']['first_seen_ids']) == 2
    (join,) = [row for row in tree['intervals'] if row['regions']['joins']]
    assert (join['larger_probe_nm'], join['smaller_probe_nm']) == (0.22, 0.215)
    assert (
        all(row['depths'] is None for row in observed['enclosed_depth'].values())
        and len(observed['enclosed_depth']) == 2
    )


def test_same_physical_volume_contains_different_deepest_support():
    cases = _frozen()['cases']
    original, buried = (cases[k]['score'] for k in study.CASES)
    a, b = (list(map(F, row['total_volume_A3'])) for row in (original, buried))
    assert max(a[0], b[0]) <= min(a[1], b[1])
    assert F(original['deepest_volume_A3'][0]) > 100 * F(buried['deepest_volume_A3'][1])
    for row, depth in ((original, 2), (buried, 3)):
        throat = row['samples'][-1]['anchors']['throat']
        assert throat['depth_hops'] == [depth]
        assert throat['region_ids'] == throat['deepest_incidence']
