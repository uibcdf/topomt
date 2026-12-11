import gzip
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.chamber_anchor_sensitivity import (
    CASE,
    _adjust_volume,
    _consensus,
    internal_model,
)
from devtools.benchlab.neck_control_predictions import model as control_model


def test_volume_adjustment_subtracts_with_outward_bounds():
    assert _adjust_volume((F(2), F(3)), [(F(1, 4), F(1, 2))], subtract=True) == (
        F(3, 2),
        F(11, 4),
    )
    assert _adjust_volume((F(2), F(3)), [(F(1, 4), F(1, 2))], subtract=False) == (
        F(9, 4),
        F(7, 2),
    )


def test_consensus_requires_every_start_to_choose_the_same_candidate():
    assert _consensus([0, 0, 0, 0]) == 0
    assert _consensus([0, 0, 0, None]) is None
    assert _consensus([0, 0, 1, 0]) is None


def test_two_internal_constrictions_only_reduce_four_wall_radii():
    source = internal_model()
    original = control_model('long_arm', float(source.probe))
    assert source.domain == original.domain
    assert [a.center for a in source.atoms] == [a.center for a in original.atoms]
    changed = [
        (a.center, a.radius)
        for a, old in zip(source.atoms, original.atoms, strict=True)
        if a.radius != old.radius
    ]
    assert set(changed) == {
        ((x, 0, z), r)
        for x, r in ((F(1, 4), F(1, 16)), (F(1, 2), F(9, 128)))
        for z in (F(-1, 4), F(1, 4))
    }


def test_anchor_sweep_keeps_geometric_target_separate_from_each_start():
    raw = (CASE / 'evaluation_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '8a2117fab3331b596ec83462e88afa2a94f18cfa1fe6359368ed3ade8c0f7ced'
    )
    reference = json.loads(gzip.decompress(raw))
    assert (
        reference['predictions_sha256']
        == sha256((CASE / 'predictions_v1.json.gz').read_bytes()).hexdigest()
    )
    phases = [p for row in reference['cases'].values() for p in row['phases'].values()]
    assert Counter(p['0'] for p in phases) == {'matched': 21, 'misplaced': 6}
    assert Counter(p['1/8'] for p in phases) == {'matched': 27}
    assert Counter(p['3/16'] for p in phases) == {
        'matched': 6,
        'misplaced': 18,
        'unresolved': 3,
    }
    assert Counter(p['consensus'] for p in phases) == {'unresolved': 27}
    internal = reference['cases']['internal']
    assert internal['expected_nm'] == '3/4'
    assert all(
        p['0'] == 'misplaced' and p['1/8'] == 'matched'
        for p in internal['phases'].values()
    )
    g = reference['internal_geometry']
    assert g['open_probe']['qualified_geometry'] and g['open_probe']['native_agrees']
    assert (
        g['high_path_free']
        and g['high_window_covered']
        and g['high_center_and_path_end_enclosed']
    )
    check = g['high_native_components']
    assert check['all_components_match']
    assert sum(m['witnesses'] for m in check['matches']) == 56
    assert sorted(m['openings'] for m in check['matches']) == [0] * 6
