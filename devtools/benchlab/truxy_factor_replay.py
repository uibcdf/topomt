"""Time one fixed-mesh experiment in a fresh private process, including readback."""

import argparse
import json
import sys
from hashlib import sha256
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from unittest.mock import patch

from devtools.benchlab import truxy_factor_review as review
from devtools.reference_validator.model import record_digest

LIVE = review.EVIDENCE / 'truxy_factor_replay_2026_12_31.json'
ARMS = ('13', '13+19', '13+16')
SCRIPTS = {
    'joint.py': 'abbce9d08c0c305dfa4aba90ef09457cc78e2724bdd9acf8395a495205239e26',
    'intake.py': '90c4b88de762f3cc383e0da8eeb1cf9ca1f26b506a4e5eee51d7bf7238d21e97',
    'receiver_replay.py': 'd7a8a45da558e4dc71587385d82667fc67e264690ce3d15b83f7313ab053cf55',
}


def stage(source: Path, destination: Path, expected: str) -> None:
    """Load only private copies of the reviewed receiver files."""
    data = source.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f'Unrecognized digest for {source.name}')
    with destination.open('xb') as handle:
        handle.write(data)


def check_run(row: dict) -> None:
    """Require an unchanged full record and public context before and after reload."""
    ref = json.loads(review.RECORD.read_text())['profiles'][row['case'] + '/0.14']
    if (
        row['arm'] not in ARMS
        or row['full'] != ref['full']
        or row['mesh'] != ref['mesh']
        or row['source'] != ref['source']
        or row['context_before'] != row['context_after']
        or not row['context_before']
        or row['dry'] != ref['dry']
    ):
        raise ValueError('Replay or saved output differs from the control')
    compact = row['arm'] == '13+19'
    clip = review.CLIPPERS[row['clipper']]
    if (
        ('13' if compact else row['arm']) != clip
        or row['bridge'] != (review.BRIDGE if compact else None)
        or bool(row['rows']) != compact
    ):
        raise ValueError('Unmatched native route')
    if row['case'] == '5cna' and (
        row['wide'] != 858
        or (compact and (row['rows'], row['returned']) != (51985, 6956))
    ):
        raise ValueError('Wrong wide or compact coverage')


def _trial(case, arm, scratch, clip_sha):
    from devtools.benchlab.wet_route_and_lineage import _restore

    joint = import_module('joint')
    times = {}
    start = perf_counter()
    clipper = joint._load_extension(scratch / '_dfn_clip.so')
    joint.clip_sha = clip_sha
    compact = arm == '13+19'
    if compact:
        joint.intake.native = import_module('centers19')
        if joint.intake.native.ABI_VERSION != 1:
            raise ValueError('Unexpected bridge ABI')
    times['load'] = perf_counter() - start
    registry = joint._public_registry_receipt
    contexts = []

    def save(topo):
        before = registry(topo)
        start = perf_counter()
        saved = _restore(topo)
        times['roundtrip'] = perf_counter() - start
        after = registry(saved)
        if (
            before != after
            or saved.to_records() != topo.to_records()
            or joint._digest(saved.dfnd.raw) != joint._digest(topo.dfnd.raw)
        ):
            raise ArithmeticError('Saved capture changed')
        contexts.extend((before['context_sha256'], after['context_sha256']))
        return before

    def timed(name, func):
        def clock(*args, **kwargs):
            start = perf_counter()
            value = func(*args, **kwargs)
            times[name] = perf_counter() - start
            return value

        return clock

    runs = []
    cls = joint.DelaunayFlowNetwork
    with (
        patch.object(joint, 'inputs', timed('input', joint.inputs)),
        patch.object(
            cls,
            'from_coordinates_and_radii',
            timed('mesh', cls.from_coordinates_and_radii),
        ),
        patch.object(joint, '_public_registry_receipt', save),
        patch.object(joint, 'report', lambda **row: runs.append(row)),
    ):
        joint.compare(clipper, case, [('joint' if compact else 'wide', 0.14)])
    (run,) = runs
    times['strict'] = run['strict']
    times['projection'] = run['wall'] - run['strict']
    metrics = run['metrics']
    record = dict(
        case=case,
        arm=arm,
        clipper=clip_sha,
        bridge=review.BRIDGE if compact else None,
        mesh=run['mesh'],
        source=run['input'],
        full=record_digest(run['results']),
        dry=list(run['results']['dry']),
        rows=metrics['rows'],
        returned=metrics['returned'],
        wide=sum(r['fixed_supports'] for r in run['route'].values()),
        context_before=contexts[0],
        context_after=contexts[1],
        times_s=times,
        query_cpu_s=run['cpu'],
        peak_kib=run['peak_kib'],
    )
    check_run(record)
    return record


def replay(bench: Path, case: str, arm: str) -> dict:
    """Select exactly one option. Run the CLI in a new interpreter per call."""
    if not __debug__ or arm not in ARMS or case not in review.RADII:
        raise ValueError('A reviewed case and arm with assertions enabled are required')
    if any(
        k in sys.modules for k in ('joint', 'intake', 'receiver_replay', 'centers19')
    ):
        raise RuntimeError('Use a fresh process per measurement')
    center = bench / 'truxy-centers-receiving-2026-12-31'
    cross = bench / 'truxy-cross-receiving-2026-12-31'
    base = bench / 'truxy-owner-candidate-2026-12-31'
    signed = arm == '13+16'
    clip_sha = next(
        k for k, v in review.CLIPPERS.items() if v == ('13+16' if signed else '13')
    )
    with TemporaryDirectory() as temp:
        scratch = Path(temp).resolve()
        for script, digest in SCRIPTS.items():
            root = (cross / 'combo') if script == 'joint.py' else center
            stage(root / script, scratch / script, digest)
        stage(
            (cross / 'sign' if signed else base) / '_dfn_clip.so',
            scratch / '_dfn_clip.so',
            clip_sha,
        )
        if arm == '13+19':
            stage(center / 'centers19.so', scratch / 'centers19.so', review.BRIDGE)
        with patch.object(sys, 'path', [str(scratch), *sys.path]):
            return _trial(case, arm, scratch, clip_sha)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bench', type=Path)
    parser.add_argument('case', choices=review.RADII)
    parser.add_argument('arm', choices=ARMS)
    args = parser.parse_args()
    print(json.dumps(replay(args.bench, args.case, args.arm), sort_keys=True))
