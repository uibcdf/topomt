import gzip
import json
from fractions import Fraction
from hashlib import sha256

from devtools.benchlab import slab_pore, two_offset_windows
from devtools.benchlab.neck_control_predictions import model as parent


def test_two_offset_windows_preserve_the_parent_hull_and_use_two_distinct_apertures():
    probe = 0.09375
    base = parent('long_arm', probe)
    source = two_offset_windows.model(probe)
    assert base.domain == source.domain
    pairs = list(zip(base.atoms, source.atoms, strict=True))
    assert all(a.source_id == b.source_id for a, b in pairs)
    moved = {
        (a.center[0], b.center[1] - a.center[1])
        for a, b in pairs
        if a.center != b.center
    }
    assert moved == {
        (Fraction(1, 4), Fraction(5, 128)),
        (-Fraction(1, 4), -Fraction(7, 128)),
    }
    assert sum(a.center != b.center for a, b in pairs) == 16
    assert sum(a.radius != b.radius for a, b in pairs) == 1


def test_split_carrier_bounds_use_other_regions_and_outside_only_components():
    from devtools.benchlab.whole_region_limit import _crossing_parts

    f = Fraction
    bounds = _crossing_parts(
        (f(3), f(3)), (f(2), f(2)), {1: (f(4), f(4)), 2: (f(1), f(1))}, {1}
    )
    assert bounds == {1: ((f(3), f(3)), (f(1), f(1)))}


def test_two_offset_transfer_keeps_the_bounded_open_counterexample():
    case = two_offset_windows.CASE
    predicted = json.loads(
        gzip.decompress((case / 'predictions_v1.json.gz').read_bytes())
    )
    raw = (case / 'bounded_scores_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '73ffc374d1b610feb60a45b94c9db973799f6336d6b4f6120ea4ea029e803384'
    )
    score = json.loads(gzip.decompress(raw))
    assert score['qualified_geometry'] and score['closed_lineage_agrees']
    assert score['receiving']['all_components_match']
    assert score['connected'] and score['added'] == []
    assert not score['transfer_passed']
    assert predicted['refined']['targets'] == []
    limit = score['regional_limit']
    assert limit['status'] == 'bounded'
    assert limit['connected_groups'] == [limit['selected_regions']]
    assert Fraction(score['scores']['baseline']['error'][0]) > Fraction(
        limit['minimum_error_nm3'][1]
    )
    missed = set(limit['selected_regions']) - set(predicted['refined']['selected'])
    assert missed == {18, 43, 45}
    for i in missed:
        row = predicted['sweep']['regions'][str(i)]
        assert row['chamber'] == row['competing'] == row['survives']


def test_slab_catalog_receipt_registers_one_channel_with_two_mouths():
    ref_raw = (slab_pore.CASE / 'reference_v1.json.gz').read_bytes()
    ref = json.loads(gzip.decompress(ref_raw))
    assert ref['input_sha256'] == sha256(slab_pore.PDB.read_bytes()).hexdigest()
    assert ref['free_axis'] and ref['has_two_distinct_ends']
    assert ref['physical']['regions'] == 1 and ref['physical']['openings'] == 2
    dfnd = json.loads(
        gzip.decompress((slab_pore.CASE / 'dfnd_v1.json.gz').read_bytes())
    )
    assert dfnd['reference_sha256'] == sha256(ref_raw).hexdigest()
    assert dfnd['midpoint_agrees'] and dfnd['physical_matches']['all_components_match']
    assert dfnd['native']['public_features'] == {'channel': 1, 'mouth': 2}
    assert dfnd['native']['midpoint_public_children'] == 2
