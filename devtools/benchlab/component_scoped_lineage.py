"""Freeze chamber predictions scoped to a uniquely selected open component."""

import argparse
import gzip
import json
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.four_window_chamber_reference import CASE
from devtools.benchlab.four_window_elbows import model as elbow_model
from devtools.benchlab.neck_control_predictions import _classify, _observe_model
from devtools.benchlab.neck_control_predictions import model as neck_model
from devtools.benchlab.neck_control_reference import PREDICTIONS as NECK_PREDICTIONS
from devtools.benchlab.offset_window import config, model
from devtools.benchlab.offset_window_evaluation import PREDICTIONS as OFFSET_PREDICTIONS
from devtools.reference_validator.model import Model
from topomt._ackredit import attributed

PROTOCOL = '8822a532e008f4f949649ff85b6b9415764cf5d6308f7f80a7321ca2b6e5098f'
ELBOW_PREDICTIONS = 'b11c432b05e4e19048d2f2b372f1353079f63a850604e1f621e68d15f7b4fd95'
CONTROLS = (
    ('long_arm', neck_model, 'neck_predictions_v1.json.gz', NECK_PREDICTIONS),
    ('moved_neck', neck_model, 'neck_predictions_v1.json.gz', NECK_PREDICTIONS),
    ('near_elbow', elbow_model, 'elbow_predictions_v1.json.gz', ELBOW_PREDICTIONS),
    ('far_elbow', elbow_model, 'elbow_predictions_v1.json.gz', ELBOW_PREDICTIONS),
    ('straight', model, 'offset_window_predictions_v1.json.gz', OFFSET_PREDICTIONS),
)


@attributed('dfnd', route='benchlab')
def observe(
    source: Model, radii: list, calibration: dict, *, backend: Literal['python', 'rust']
) -> dict:
    """Predict on the selected component and retain complete cut inventories."""
    row = _observe_model(source, radii, backend=backend, component_scoped=True)
    if row['status'] == 'selected':
        _classify(row, calibration)
        supports = row['supports']
        supports['equal_votes'] = sorted(
            set(supports['relative_or_tied']) - set(supports['relative'])
        )
    return row


def _both(source: Model, radii: list, calibration: dict) -> dict:
    python = observe(source, radii, calibration, backend='python')
    rust = observe(source, radii, calibration, backend='rust')
    receipts = dict(
        python=python.pop('scientific_attribution', None),
        rust=rust.pop('scientific_attribution', None),
    )
    if python != rust:
        raise ValueError('Component-scoped predictions differ between backends')
    return dict(python, scientific_attribution=receipts)


def predict() -> dict:
    """Replay five controls and predict the previously withheld offset case."""
    if (
        sha256((CASE / 'component_lineage_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The lineage protocol changed')
    calibration = _read('neck_predictions_v1.json.gz', NECK_PREDICTIONS)['calibration']
    controls = {}
    for state, fixture, filename, digest in CONTROLS:
        old = _read(filename, digest)['states'][state]
        r = [cut['probe_nm'] for cut in old['cuts']]
        new = _both(fixture(state, r[0]), r, calibration)
        for key in (
            'cuts',
            'status',
            'lineage',
            'inclusions',
            'signatures',
            'supports',
            'votes',
        ):
            actual = json.loads(json.dumps(new[key]))
            if key == 'supports' and 'equal_votes' not in old[key]:
                actual.pop('equal_votes')
            if actual != old[key]:
                raise ValueError(f'Component-scoped replay differs on {state}: {key}')
        controls[state] = dict(
            result_keys=[cut['result_key'] for cut in new['cuts']],
            scientific_attribution=new['scientific_attribution'],
        )
    radii = config()['probe_radii_nm']
    return dict(
        schema='topomt.benchlab.component-scoped-lineage.predictions/1',
        protocol_sha256=PROTOCOL,
        calibration_predictions_sha256=NECK_PREDICTIONS,
        offset_previous_predictions_sha256=OFFSET_PREDICTIONS,
        controls=controls,
        offset=_both(model('offset', radii[0]), radii, calibration),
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
