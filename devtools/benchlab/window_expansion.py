"""Freeze graph predictions for wider passages immediately beyond a chamber window."""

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
from devtools.benchlab.neck_control_predictions import (
    INPUT as STRAIGHT_INPUT,
)
from devtools.benchlab.neck_control_predictions import (
    _classify,
    _observe_model,
)
from devtools.benchlab.neck_control_predictions import model as straight_model
from devtools.reference_validator.model import Model, point
from topomt._ackredit import attributed

INPUT = '2a8ef3cb3529868445414f78f7ce5466526084945e915c6028d1d7b46bdb7dff'
PROTOCOL = '98bc375c9d42b65450c3ee80fd6819623836eef3102a4fc68936bc8763470da5'


def config() -> dict:
    """Read the registered experiment and verify its parent identity."""
    cfg = _read('window_expansion_input_v1.json', INPUT)
    if (
        sha256((CASE / 'window_expansion_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
        or cfg['straight_input_sha256'] != STRAIGHT_INPUT
    ):
        raise ValueError('Changed window expansion protocol or parent')
    return cfg


def model(state: str, radius: float) -> Model:
    """Apply the registered radius edits to the long arm with fixed atom IDs."""
    cfg = config()
    if state not in cfg['reduced_sites_lattice']:
        raise ValueError(f'Unknown window expansion {state}')
    base = straight_model('long_arm', radius)
    h = Fraction(cfg['spacing_nm'])
    edits = {point([h * v for v in p]) for p in cfg['reduced_sites_lattice'][state]}
    if not edits <= {a.center for a in base.atoms if a.radius == h / 2}:
        raise ValueError('Missing regular atoms at the registered sites')
    new_radius = Fraction(cfg['reduced_radius_nm'])
    atoms = tuple(
        replace(a, radius=new_radius) if a.center in edits else a for a in base.atoms
    )
    return replace(base, atoms=atoms, source_sha256=INPUT)


@attributed('dfnd', route='benchlab')
def observe(state: str, *, backend: Literal['python', 'rust']) -> dict:
    """Apply the fixed straight-arm rules before revealing the physical reference."""
    cfg = config()
    trained = _read(
        'neck_predictions_v1.json.gz', cfg['calibration_predictions_sha256']
    )
    radii = cfg['probe_radii_nm']
    row = _observe_model(model(state, radii[0]), radii, backend=backend)
    if row['status'] == 'selected':
        _classify(row, trained['calibration'])
        supports = row['supports']
        supports['equal_votes'] = sorted(
            set(supports['relative_or_tied']) - set(supports['relative'])
        )
    return row


def predict() -> dict:
    """Freeze the identical native predictions with separate attribution receipts."""
    cfg = config()
    states = {}
    for state in cfg['reduced_sites_lattice']:
        python = observe(state, backend='python')
        rust = observe(state, backend='rust')
        receipts = dict(
            python=python.pop('scientific_attribution', None),
            rust=rust.pop('scientific_attribution', None),
        )
        if python != rust:
            raise ValueError(f'Native graph predictions disagree on {state}')
        states[state] = dict(python, scientific_attribution=receipts)
    return dict(
        schema='topomt.benchlab.window-expansion.predictions/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        calibration_predictions_sha256=cfg['calibration_predictions_sha256'],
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
