"""Freeze chamber predictions when the east window aperture moves sideways."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.four_window_chamber_reference import CASE
from devtools.benchlab.neck_control_predictions import INPUT as STRAIGHT_INPUT
from devtools.benchlab.neck_control_predictions import _classify, _observe_model
from devtools.benchlab.neck_control_predictions import model as straight_model
from devtools.reference_validator.model import Model, point
from topomt._ackredit import attributed

INPUT = '57becf3611b167730256da48f9a916f7df19470898a677e616d94f8dd8a777a7'
PROTOCOL = '840b6fe9135942755ca9f38bd429e48178acf823f6699ba270db90b5e91af56c'
STATES = ('straight', 'offset')


def config() -> dict:
    """Read and authenticate the registered paired control."""
    cfg = _read('offset_window_input_v1.json', INPUT)
    if (
        sha256((CASE / 'offset_window_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
        or cfg['straight_input_sha256'] != STRAIGHT_INPUT
    ):
        raise ValueError('The registered window protocol or parent has changed')
    return cfg


def model(state: str, radius: float) -> Model:
    """Translate the registered ring while preserving atom identities and the hull."""
    if state not in STATES:
        raise ValueError(f'Unknown window control {state}')
    base = straight_model('long_arm', radius)
    if state == 'straight':
        return base
    cfg = config()
    return _move_ring(base, cfg, cfg['translation_lattice'], INPUT)


def _move_ring(
    base: Model, cfg: dict, translation_lattice: list[float], source_sha256: str
) -> Model:
    spacing = Fraction(cfg['spacing_nm'])
    moved = {point([v * spacing for v in p]) for p in cfg['gate_sites_lattice']}
    delta = point([Fraction(v) * spacing for v in translation_lattice])
    if not moved <= {a.center for a in base.atoms}:
        raise ValueError('Missing atom in the registered window ring')
    return replace(
        base,
        source_sha256=source_sha256,
        atoms=tuple(
            replace(
                a, center=point([v + dv for v, dv in zip(a.center, delta, strict=True)])
            )
            if a.center in moved
            else a
            for a in base.atoms
        ),
    )


@attributed('dfnd', route='benchlab')
def observe(state: str, *, backend: Literal['python', 'rust']) -> dict:
    """Apply the calibrated graph estimator on a paired, frozen probe schedule."""
    cfg = config()
    radii = cfg['probe_radii_nm']
    training = _read(
        'neck_predictions_v1.json.gz', cfg['calibration_predictions_sha256']
    )['calibration']
    row = _observe_model(model(state, radii[0]), radii, backend=backend)
    if row['status'] == 'selected':
        _classify(row, training)
        supports = row['supports']
        supports['equal_votes'] = sorted(
            set(supports['relative_or_tied']) - set(supports['relative'])
        )
    return row


def predict() -> dict:
    """Freeze agreement before evaluating the independent references."""
    states = {}
    for state in STATES:
        python = observe(state, backend='python')
        rust = observe(state, backend='rust')
        receipts = dict(
            python=python.pop('scientific_attribution', None),
            rust=rust.pop('scientific_attribution', None),
        )
        if python != rust:
            raise ValueError(f'Native predictions disagree on {state}')
        states[state] = dict(python, scientific_attribution=receipts)
    return dict(
        schema='topomt.benchlab.offset-window.predictions/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        calibration_predictions_sha256=config()['calibration_predictions_sha256'],
        states=states,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_bytes(
        gzip.compress(
            json.dumps(predict(), sort_keys=True, separators=(',', ':')).encode(),
            mtime=0,
        )
    )
