import gzip
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.chamber_longitudinal_profile import CASE, _profile_type, _step


def test_profile_preserves_recovery_followed_by_narrowing_as_mixed():
    assert _profile_type(['comparable', 'down', 'up']) == 'recovery'
    assert _profile_type(['down', 'up', 'down']) == 'mixed'
    assert _profile_type(['down', 'down', 'down']) == 'sustained_narrowing'
    assert _profile_type(['down', 'comparable']) == 'terminal_control'
    assert _profile_type(['down', 'unresolved', 'up']) == 'unresolved'


def test_width_step_requires_certified_difference_beyond_tolerance():
    old = (F(1), F(1))
    assert _step(old, (F(9, 10), F(11, 10))) == 'comparable'
    assert _step(old, (F(79, 100), F(81, 100))) == 'down'
    assert _step(old, (F(119, 100), F(121, 100))) == 'up'
    assert _step(old, (F(89, 100), F(91, 100))) == 'unresolved'


def test_profile_recovers_the_controls_and_preserves_the_unresolved_mixed_case():
    raw = (CASE / 'evaluation_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '76d6fdcf98979d904ffa99358802298744401424d3ffccde18a6f26d3d0a2063'
    )
    reference = json.loads(gzip.decompress(raw))
    predicted_raw = (CASE / 'predictions_v1.json.gz').read_bytes()
    assert sha256(predicted_raw).hexdigest() == reference['predictions_sha256']
    predicted = json.loads(gzip.decompress(predicted_raw))
    scores = [
        row for case in reference['cases'].values() for row in case['phases'].values()
    ]
    assert Counter(row['window'] for row in scores) == {'matched': 18, 'unresolved': 3}
    assert Counter(row['raw_mean'] for row in scores) == {'matched': 15, 'misplaced': 6}
    assert Counter(row['stable_mean'] for row in scores) == {
        'matched': 12,
        'unresolved': 9,
    }
    for phase in ('0', '1/4', '1/2'):
        cases = reference['cases']
        assert cases['serial']['phases'][phase]['window'] == 'matched'
        assert cases['taper']['phases'][phase]['window'] == 'matched'
        assert cases['mixed']['phases'][phase]['window'] == 'unresolved'
        assert predicted['cases']['mixed']['phases'][phase]['changes'] == [
            'down',
            'up',
            'down',
        ]
    h = reference['held_out']
    assert h['qualified_geometry'] and h['native_agrees']
    radii = reference['critical_radii_nm']['mixed']
    assert F(radii['second']) < F(radii['third']) > F(radii['mouth'])
    for name in ('mixed', 'moved'):
        case = predicted['cases'][name]
        phase = case['phases']['0']
        section = phase['sections'][0]
        following = case['spans'][phase['span_keys'][1]]
        assert F(section['area_nm2'][1]) < F(following['mean_nm2'][0])
