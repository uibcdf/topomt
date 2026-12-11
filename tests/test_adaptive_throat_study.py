import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product

from devtools.benchlab import adaptive_throat_study as study


def test_late_carrier_has_exactly_the_limiting_ring_clearance():
    model = study.fixture('late')
    x0, s, step = F(1, 4), F(3, 8), F(1, 2)
    corners = {a.center for a in model.atoms if a.source_id in [9, 10, 11, 15]}
    assert corners == {(x0, -s, s), (x0, s, -s), (x0, s, s), (x0 + step, s, s)}
    assert {a.center for a in model.atoms if a.radius == F(5, 16)} == {
        (x0, y, z) for y, z in product((-s, s), repeat=2)
    }
    assert step**2 < 2 * s**2
    # Thus y + z >= 2*s*t for every point of the carrier by convexity.
    assert all(y + z >= 2 * s * (x - x0) / step for x, y, z in corners)
    assert all(
        a.radius <= F(5, 16) and abs(a.center[1]) == abs(a.center[2]) == s
        for a in model.atoms
    )


def test_transfer_has_a_different_threshold_and_the_same_closed_sides():
    model = study.fixture('long')
    assert len(model.atoms) == 20 and model.probe == F(0.215)
    assert max(a.radius for a in model.atoms) == F(39, 128)
    for a in model.atoms:
        assert (F(0.220) + a.radius) ** 2 < 2 * F(3, 8) ** 2
        assert (model.probe + a.radius) ** 2 > F(3, 8) ** 2 + F(1, 4) ** 2


def test_endpoints_are_checked_after_selection():
    raw = (study.prior.CASE / 'adaptive_throat_results_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '5f9cb90dc3eabf61b001ccd41f33fd8998e28254c7c099e5b347513ebda38e20'
    )
    saved = json.loads(gzip.decompress(raw))
    assert saved['rule_sha256'] == study.RULE
    assert saved['protocol_sha256'] == study.PROTOCOL
    assert saved['input_sha256'] == study.INPUT
    for name in ('early', 'late', 'long'):
        result = study.measure(name)
        archived = saved['cases'][name]
        for key in ('proofs', 'scores', 'expected', 'loss_checks'):
            assert archived[key] == json.loads(json.dumps(result[key]))
        for key in ('bounds', 'sides', 'carriers', 'crossings', 'incident_on_losses'):
            assert archived['search'][key] == json.loads(
                json.dumps(result['search'][key])
            )
        assert len(result['search']['samples']) == 20
        assert not result['scores']['wrong'] and not result['straddling']
        assert result['scores']['undecided'] == ([15] if name == 'late' else [])
        assert result['search']['status'] == 'separate'
        assert [p['regions'] for p in result['proofs']] == [1, 2]
        assert all(p['openings'] == 2 for p in result['proofs'])
        assert result['analytic_bracket']
        assert result['scientific_attribution']['references']
        if name == 'late':
            assert result['loss_15'] == result['search']['bounds']
            assert result['search']['carriers'][15] == (9, 10, 11, 15)
            assert [p['regions'] for p in result['loss_checks'][15]] == [1, 0]
        if name == 'long':
            assert result['former_probe_status'] == 'joined'
            assert len(result['scores']['correct']) == 24
