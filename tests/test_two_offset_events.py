import gzip
import json
from hashlib import sha256

from devtools.benchlab.two_offset_event_reference import PREDICTIONS
from devtools.benchlab.two_offset_events import WIDTH, _bisect
from devtools.benchlab.two_offset_windows import CASE


def test_bisection_resolves_distinct_events_and_retains_censored_endpoints():
    thresholds = {'chamber': 1.75, 'competing': 1.25, 'survives': 1.875, 'censored': 3}
    observed = []

    def sample(radius):
        observed.append(radius)
        return {name for name, limit in thresholds.items() if radius < limit}

    result = _bisect(
        dict(chamber=[1, 2], competing=[1, 2], survives=[1, 2], censored=[2, None]),
        sample,
    )
    assert result['chamber'][0] > result['competing'][1]
    assert result['survives'][0] > result['chamber'][1]
    assert result['censored'] == [2, None]
    assert len(set(observed)) == len(observed)
    assert all(
        0 < result[k][1] - result[k][0] <= WIDTH
        for k in ('chamber', 'competing', 'survives')
    )


def test_independent_event_receipt_preserves_direct_and_indirect_paths():
    raw = (CASE / 'events_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == PREDICTIONS
    events = json.loads(gzip.decompress(raw))
    reference = json.loads(
        gzip.decompress((CASE / 'event_reference_v1.json.gz').read_bytes())
    )
    assert reference['predictions_sha256'] == PREDICTIONS
    assert events['status'] == reference['status'] == 'measured'
    assert reference['first_separations']['chamber'] == {}
    (witness_check,) = reference['hull_checks']
    assert witness_check['receiving']['all_components_match']
    assert witness_check['targets']['28']['competitor_ids']
    assert not witness_check['targets']['28']['chamber_ids']
    for key, local in reference['occupancy_and_faces'].items():
        v = events['intervals'][key]
        assert v['chamber'] == v['competing'] == v['survives']
        assert 0 < v['survives'][1] - v['survives'][0] <= WIDTH
        assert [r['independent_region_count'] for r in local['local_checks']] == [1, 0]
    local = reference['occupancy_and_faces']['18']
    assert not local['current_paths']['competing']['without_other_seeds']
    assert local['current_paths']['competing']['shortest'][1]['open_ancestor'] == 21
    assert local['earlier_direct_losses'][0]['whole_face_region_counts'] == [1, 0]
    for key in ('43', '45'):
        direct = reference['occupancy_and_faces'][key]['direct_routes']
        assert all(p[0]['whole_face_region_counts'] == [1, 0] for p in direct.values())
