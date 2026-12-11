import gzip
import json
from fractions import Fraction
from hashlib import sha256


def test_blind_flank_removes_one_atom_and_preserves_the_hull():
    from devtools.benchlab.blind_flank import model
    from devtools.benchlab.neck_control_predictions import model as straight

    base = straight('long_arm', 0.09375)
    branch = model(0.09375)
    (removed,) = set(base.atoms) - set(branch.atoms)
    assert removed.center == (Fraction(1, 2), Fraction(1, 4), 0)
    assert removed.radius == Fraction(1, 8)
    assert branch.atoms == tuple(a for a in base.atoms if a != removed)
    assert branch.domain == base.domain
    assert branch.probe == base.probe


def test_branch_location_has_one_connected_interior_and_attachment():
    from devtools.benchlab.blind_flank_evaluation import _single_attachment

    attachment = dict(free=True, region=1, opening=1)
    tip = dict(free=True, region=1, opening=None)
    locations = dict(attachment=attachment, tip=tip)
    assert _single_attachment(dict(regions=1, openings=1, locations=locations))
    assert not _single_attachment(dict(regions=1, openings=2, locations=locations))
    assert not _single_attachment(
        dict(regions=1, openings=1, locations=dict(locations, tip=dict(tip, region=2)))
    )


def test_saved_blind_flank_couples_an_independent_branch_and_frozen_votes():
    from devtools.benchlab.blind_flank import INPUT, PROTOCOL
    from devtools.benchlab.blind_flank_evaluation import PREDICTIONS
    from devtools.benchlab.four_window_chamber_reference import CASE

    p_raw = (CASE / 'blind_flank_predictions_v1.json.gz').read_bytes()
    r_raw = (CASE / 'blind_flank_reference_v1.json.gz').read_bytes()
    p, r = [json.loads(gzip.decompress(raw)) for raw in (p_raw, r_raw)]
    s = json.loads((CASE / 'blind_flank_scores_v1.json').read_bytes())
    assert PREDICTIONS == sha256(p_raw).hexdigest() == r['predictions_sha256']
    assert s['predictions_sha256'] == PREDICTIONS
    assert s['reference_sha256'] == sha256(r_raw).hexdigest()
    assert p['input_sha256'] == r['input_sha256'] == INPUT
    assert p['protocol_sha256'] == r['protocol_sha256'] == PROTOCOL
    assert r['one_branch_attachment'] and r['lateral_centerline']
    assert r['open_chamber_equals_straight']['certified']
    assert r['four_distinct_open_mouths_and_windows']
    assert all(r['closed_central_boundaries'])
    assert Fraction(r['exterior_growth_nm3'][0]) > 0

    p = p['prediction']
    assert s['status'] == p['status'] == 'selected'
    assert s['graph_change']['status'] == 'measured'
    assert s['graph_change']['added_east_carriers']
    assert s['graph_change']['before'] == [57, 84, 4]
    assert s['graph_change']['after'] == [61, 88, 4]
    assert all(c['incidence_agrees'] for c in s['checks'])
    assert all(c['identity_agrees'] for c in s['checks'][1:])
    assert all(c['hull']['regions'] == 7 for c in r['cuts'][1:])
    assert set(s['ties']) == set(p['votes']['relative'])
    assert set(p['supports']['equal_votes']) == {
        int(region) for region, row in s['ties'].items() if row['equal_vote']
    }
    for anchor in s['native_branch_anchors'].values():
        assert anchor['access'] == 'open' and anchor['east_carriers']
        assert set(anchor['regions']).isdisjoint(map(int, s['ties']))
    zero = ['0', '0']
    assert s['scores']['relative_or_tied']['missed'] == zero
    assert s['scores']['relative_or_tied']['excess'] == zero
    assert s['scores']['equal_votes']['captured'] == s['scores']['relative']['missed']
    assert Fraction(s['scores']['equal_votes']['captured'][0]) > 0
    assert s['scores']['equal_votes']['excess'] == zero
    assert sorted((t['equal_vote'], t['location']) for t in s['ties'].values()) == [
        (False, 'arm'),
        (True, 'central'),
        (True, 'central'),
    ]
