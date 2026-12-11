"""Freeze native chamber predictions for a blind lateral branch."""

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

INPUT = 'b960f506327ee9bec95422dd92e101a200256c5bf603db7ac970e4b4a9a2fc7b'
PROTOCOL = 'dd0863a64dbe31fd360419efb7eab6f2669c94bc51b9f3683991a5e32e6f91aa'


def config() -> dict:
    """Read the fixed experimental design and check its source identities."""
    cfg = _read('blind_flank_input_v1.json', INPUT)
    if (
        sha256((CASE / 'blind_flank_protocol.md').read_bytes()).hexdigest() != PROTOCOL
        or cfg['straight_input_sha256'] != STRAIGHT_INPUT
    ):
        raise ValueError('The registered branch protocol or parent has changed')
    return cfg


def position(lattice: list) -> tuple[Fraction, Fraction, Fraction]:
    """Convert a registered coordinate to exact nanometers."""
    h = Fraction(config()['spacing_nm'])
    return point([h * Fraction(v) for v in lattice])


def model(radius: float) -> Model:
    """Remove the flank atom while preserving all other source atom IDs."""
    base = straight_model('long_arm', radius)
    vacant = position(config()['vacancy_lattice'])
    if vacant not in {a.center for a in base.atoms}:
        raise ValueError('The registered vacancy must remove one existing atom')
    return replace(
        base,
        atoms=tuple(a for a in base.atoms if a.center != vacant),
        source_sha256=INPUT,
    )


@attributed('dfnd', route='benchlab')
def observe(*, backend: Literal['python', 'rust']) -> dict:
    """Apply the frozen rules to the unlabeled graph across the three cuts."""
    cfg = config()
    radii = cfg['probe_radii_nm']
    calibration = _read(
        'neck_predictions_v1.json.gz', cfg['calibration_predictions_sha256']
    )['calibration']
    row = _observe_model(model(radii[0]), radii, backend=backend)
    if row['status'] == 'selected':
        _classify(row, calibration)
        supports = row['supports']
        supports['equal_votes'] = sorted(
            set(supports['relative_or_tied']) - set(supports['relative'])
        )
    return row


def predict() -> dict:
    """Freeze matching predictions and retain both scientific receipts."""
    python = observe(backend='python')
    rust = observe(backend='rust')
    receipts = dict(
        python=python.pop('scientific_attribution', None),
        rust=rust.pop('scientific_attribution', None),
    )
    if python != rust:
        raise ValueError('Native graph predictions disagree on the blind flank')
    return dict(
        schema='topomt.benchlab.blind-flank.predictions/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        calibration_predictions_sha256=config()['calibration_predictions_sha256'],
        prediction=dict(python, scientific_attribution=receipts),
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
