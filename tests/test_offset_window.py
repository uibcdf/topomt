import gzip
import json
from fractions import Fraction
from hashlib import sha256

import pytest


def test_offset_translates_only_eight_gate_atoms():
    from devtools.benchlab.offset_window import model

    base = model('straight', 0.09375)
    offset = model('offset', 0.09375)
    assert offset.domain == base.domain
    changed = []
    for a, b in zip(base.atoms, offset.atoms, strict=True):
        assert a.source_id == b.source_id and a.radius == b.radius
        if a.center != b.center:
            assert a.center[0] == b.center[0] == Fraction(1, 4)
            assert b.center[1] - a.center[1] == Fraction(1, 16)
            assert a.center[2] == b.center[2]
            changed.append(a.center)
    assert len(changed) == 8
    with pytest.raises(ValueError, match='Unknown'):
        model('other', 0.09375)


def test_exact_east_path_uses_the_shifted_window():
    from devtools.benchlab.offset_window_evaluation import _check_open_paths

    assert _check_open_paths('straight') == dict(
        east_path_free=True, old_aperture_free=True
    )
    assert _check_open_paths('offset') == dict(
        east_path_free=True, old_aperture_free=False
    )


def test_saved_offset_window_keeps_abstention_and_independent_receipts():
    from devtools.benchlab.four_window_chamber_reference import CASE
    from devtools.benchlab.offset_window import INPUT, PROTOCOL
    from devtools.benchlab.offset_window_evaluation import PREDICTIONS

    p_raw = (CASE / 'offset_window_predictions_v1.json.gz').read_bytes()
    r_raw = (CASE / 'offset_window_reference_v1.json.gz').read_bytes()
    p, r = [json.loads(gzip.decompress(raw)) for raw in (p_raw, r_raw)]
    s = json.loads((CASE / 'offset_window_scores_v1.json').read_bytes())
    assert PREDICTIONS == sha256(p_raw).hexdigest() == r['predictions_sha256']
    assert s['predictions_sha256'] == PREDICTIONS
    assert s['reference_sha256'] == sha256(r_raw).hexdigest()
    assert p['input_sha256'] == r['input_sha256'] == INPUT
    assert p['protocol_sha256'] == r['protocol_sha256'] == PROTOCOL
    assert [cut['probe_nm'] for cut in r['states']['straight']['cuts']] == [
        cut['probe_nm'] for cut in r['states']['offset']['cuts']
    ]
    outcome = s['states']['offset']
    control = s['states']['straight']
    assert control['status'] == 'selected'
    assert control['scores']['relative_or_tied']['excess'] == ['0', '0']
    assert (
        outcome['status'] == p['states']['offset']['status'] == 'missing_open_component'
    )
    assert not outcome['qualified_geometry']
    assert 'scores' not in outcome and 'ties' not in outcome
    offset = r['states']['offset']
    assert offset['center_has_four_mouths'] and offset['one_open_central_region']
    assert offset['east_path_free'] and not offset['old_aperture_free']
    assert all(offset['closed_central_boundaries'])
    assert [(c['hull']['regions'], c['hull']['openings']) for c in offset['cuts']] == [
        (3, 4),
        (9, 0),
        (7, 0),
    ]
    assert all(check['incidence_agrees'] for check in outcome['checks'])
    assert all(
        len(check['inside']) == check['central_regions'] == 1
        for check in outcome['checks'][1:]
    )
    receipt = outcome['open_component_receiving']
    assert receipt['all_components_match']
    detached = [m for m in receipt['matches'] if m['openings'] == 0]
    volume = {c['id']: c['volume_nm3'] for c in offset['cuts'][0]['hull']['components']}
    assert len(detached) == 2
    for item in detached:
        assert item['witnesses_in_central_box'] == 0
        assert Fraction(volume[item['reference_region']][0]) > 0
