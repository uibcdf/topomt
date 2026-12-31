"""Keep diagnostic arithmetic opt-in and independent of the triangulator."""

import json
from hashlib import sha256
from pathlib import Path

import pytest

from devtools.benchlab import trux_clipper_replay as trial


class _Diagnostic:
    def __init__(self):
        self.enabled = False
        self.calls = 0

    def set_fixed_cutoff(self, value):
        self.enabled = value

    def cutoff_routes(self):
        return [[0, n * self.calls, 0] for n in (289, 561, 8)]


def test_fixed_cutoff_rejects_an_unreviewed_binary_before_loading(
    tmp_path, monkeypatch
):
    path = tmp_path / 'unrelated.so'
    path.write_bytes(b'unknown')
    monkeypatch.setattr(trial, '_load_extension', lambda _: pytest.fail('loaded'))
    with pytest.raises(ValueError, match='digest'):
        with trial._clipper(path, 'fixed'):
            pass


@pytest.mark.parametrize('mode', ['fixed', 'bigint'])
def test_receiver_measures_deltas_and_resets_even_on_failure(
    tmp_path, monkeypatch, mode
):
    path = tmp_path / 'diagnostic.so'
    path.write_bytes(b'fixture')
    extension = _Diagnostic()
    extension.calls = 2
    monkeypatch.setattr(trial, '_load_extension', lambda _: extension)
    monkeypatch.setattr(trial, 'OWNER_SHA256', sha256(path.read_bytes()).hexdigest())
    with trial._clipper(path, mode) as (native, counts):
        assert native.enabled is (mode == 'fixed')
        native.calls += int(native.enabled)
    assert counts['fixed_supports'] == ([289, 561, 8] if mode == 'fixed' else [0] * 3)
    assert not extension.enabled
    with pytest.raises(RuntimeError, match='interrupted'):
        with trial._clipper(path, mode):
            raise RuntimeError('interrupted')
    assert not extension.enabled


def test_default_receiver_does_not_require_experimental_symbols(tmp_path, monkeypatch):
    path = tmp_path / 'baseline.so'
    path.write_bytes(b'unchanged')
    baseline = object()
    monkeypatch.setattr(trial, '_load_extension', lambda _: baseline)
    with trial._clipper(path, None) as (native, metrics):
        assert native is baseline
        assert metrics == {}


def test_received_probe_cuts_preserve_the_scipy_capture_and_use_all_wide_supports():
    evidence = Path(__file__).resolve().parents[2] / 'devguide/evidence'
    controls = json.loads(
        (evidence / 'truxy_cpu_public_readback_2026_12_30.json').read_bytes()
    )
    trial_data = json.loads(
        (evidence / 'truxy_owner_receiving_2026_12_31.json').read_bytes()
    )
    wide = trial_data['wide']
    assert wide['widths'] == {'129': 432, '130': 218, '131': 194, '132': 14}
    assert len({row['exact_sha256'] for row in wide['arms']}) == 1
    assert [row['fixed'] for row in wide['arms']] == [False, True, True, False]
    for row in wide['synthetic']:
        assert row['trial']['exact_sha256'] == row['baseline']['exact_sha256']
    for case, count in [('5cna', 93028), ('2pk4', 8056), ('separated_gates', 0)]:
        control = controls['cases'][case]['scipy']
        runs = trial_data['cases'][case]
        assert len(runs) == 2
        for row in [control, *runs.values()]:
            assert row['provider'] == 'scipy' and not row['reciprocal']
            assert row['query'] == control['query']
            assert row['ordered_dry_edges'] == count
            assert row['ordered_dry_sha256'] == control['ordered_dry_sha256']
            assert row['source_sha256'] == control['source_sha256']
            # Each fresh source occurrence has its own local identity.
            # The replay checks it before and after each trusted reload.
            assert row['signature']['public_readback'].pop('context_sha256')
            assert len(row['signature']['normalized']) == 14
            assert row['signature'] == control['signature']
        fixed = runs['fixed']
        assert fixed['clipper_sha256'] == trial.OWNER_SHA256
        counts = [289, 561, 8] if case == '5cna' else [0] * 3
        assert fixed['owner_search']['fixed_supports'] == counts
        if case == '5cna':
            assert runs['bigint']['clipper_sha256'] == trial.OWNER_SHA256
            assert runs['bigint']['owner_search']['fallback_supports'] == counts
        else:
            assert runs['baseline']['clipper_sha256'] == control['clipper_sha256']
