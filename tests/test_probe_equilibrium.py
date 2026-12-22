"""Read a synthetic probe-radius change against the frozen volume reference."""

import json
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.junction_profile_study import log_volume_ratio
from devtools.benchlab.probe_access_volumes import native_result
from devtools.reference_validator.model import Model
from devtools.reference_validator.verify._interval import _Interval
from tests.test_center_volume_balance import _volume
from topomt.dfnd.api import _topography_from_dfnd_result

ROOT = Path(__file__).resolve().parents[1]
SHELL = (
    ROOT
    / 'devguide/evidence/reference_validator_edge_volume_v1'
    / 'original_retry/shell_with_opening'
)
REFERENCES = (
    'fafc8080a61bb1a2ffa725e1063349a4ad257098a112baaf9042a70105686f51',
    '806ef0db1bd9ff490d3e8d83ce033f47fba7e8a98d67bd90c11b2656a843fa2f',
    'aa14ab759d7a66ff848bbd441ff6934d136f08d42d3e932942cd2f8f895a2a3b',
)


def _shell_profile(index):
    folder = SHELL / f'profile_{index}'
    model = Model.from_record(json.loads((folder / 'model.json').read_bytes()))
    receipt = (folder / 'verification.json').read_bytes()
    assert sha256(receipt).hexdigest() == REFERENCES[index]
    saved = json.loads(receipt)
    assert saved['model_sha256'] == model.digest
    assert saved['verification_status'] == 'accepted'
    assert saved['total_precision_status'] == 'resolved'
    assert saved['volume_unit'] == 'nm**3'
    bounds = _Interval(
        *(F(*map(int, saved[f'volume_{end}'])) for end in ('lower', 'upper'))
    )
    return model, saved, bounds


def _match(a, b):
    assert max(a.lower, b.lower) <= min(a.upper, b.upper)
    assert max(a.upper, b.upper) - min(a.lower, b.lower) < F(1, 10**10)


def test_shell_free_energy_tracks_fit_across_closure_and_loss_of_fit():
    profiles = [_shell_profile(i) for i in range(len(REFERENCES))]
    first = profiles[0][0]
    volumes = []
    for (model, ref, bounds), openings in zip(profiles, (1, 0, 0), strict=True):
        assert model.atoms == first.atoms and model.domain == first.domain
        assert model.source_sha256 == first.source_sha256
        network, raw = native_result(model, backend='python')
        topo = _topography_from_dfnd_result(None, network, raw)
        view = topo.get_center_volume_balance()
        assert len(view['components']) == ref['n_components']
        assert (
            sum(len(c['opening_ids']) for c in view['components'].values()) == openings
        )
        values = {name: _volume(view[name]) for name in ('fit', 'ocean', 'enclosed')}
        _match(values['fit'], bounds)
        if openings:
            assert values['ocean'].lower > 0 and values['enclosed'].upper == 0
        elif ref['n_components']:
            assert values['enclosed'].lower > 0 and values['ocean'].upper == 0
        else:
            assert values['fit'].upper == 0
        volumes.append(values['fit'])

    ratio = volumes[1] / volumes[0]
    _match(ratio, profiles[1][2] / profiles[0][2])
    assert round(float(ratio.lower), 8) == 0.08194866
    lo, hi = map(Decimal, log_volume_ratio(volumes[0], volumes[1]))
    ref_lo, ref_hi = map(Decimal, log_volume_ratio(profiles[0][2], profiles[1][2]))
    assert max(lo, ref_lo) <= min(hi, ref_hi)
    assert round(lo, 6) == Decimal('2.501662')
    assert round(-hi, 6) == Decimal('-2.501662')
    assert log_volume_ratio(volumes[0], volumes[2]) == ['Infinity'] * 2
