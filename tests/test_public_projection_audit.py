import json

from devtools.benchlab.public_projection_audit import AUDIT, audit


def test_public_projection_replays_both_families_and_physical_openings():
    expected = json.loads(AUDIT.read_bytes())
    assert audit(backend='python') == expected
    offset = expected['window']['offset']
    assert offset[0]['strict']['registered'] == {'channel': 1, 'mouth': 4, 'void': 2}
    assert offset[1]['strict']['registered'] == {'void': 9}
    assert offset[1]['local_capacity'] == {'void': 8, 'percolating': 1}
    regular = expected['walls']['pathological_perfect_cube'][0]['strict']
    displaced = expected['walls']['pathological_jittered_cube'][0]['strict']
    assert regular['physical_openings'] == displaced['physical_openings'] == 49
    assert regular['registered'] == {'percolating': 1}
    assert displaced['registered'] == {'channel': 1, 'mouth': 49}
