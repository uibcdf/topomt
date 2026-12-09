"""Apply the frozen straight-arm chamber rules to two registered bend positions."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab.atomic_junction_reference import lattice_model, vacant_sites
from devtools.benchlab.four_window_chamber_reference import CASE
from devtools.benchlab.neck_control_predictions import _classify, _observe_model
from devtools.reference_validator.model import Model, point
from topomt._ackredit import attributed

INPUT = '727f00e4daeee3f9333b428835edd37aefdf96d9b50003fdbd2a1cf9c5a57c31'
PROTOCOL = 'a57371c12356e8b2727966aba74c313868aa41bb0136874c14230abfa54e9c5b'


def config() -> dict:
    """Receive the fixed lattice and comparison protocol."""
    raw = (CASE / 'elbow_input_v1.json').read_bytes()
    if (
        sha256(raw).hexdigest() != INPUT
        or sha256((CASE / 'elbow_protocol.md').read_bytes()).hexdigest() != PROTOCOL
    ):
        raise ValueError('Changed elbow protocol or inputs')
    return json.loads(raw)


def model(state: str, radius: float) -> Model:
    """Build the chamber, its three straight arms and the right-angled fourth arm."""
    cfg = config()
    if state not in cfg['east_elbows_lattice']:
        raise ValueError(f'Unknown bend position {state}')
    bend = cfg['east_elbows_lattice'][state]
    terminal = [bend[0], cfg['turned_outlet_y_lattice'], 0]
    routes = [*cfg['fixed_vacant_segments'], [[0, 0, 0], bend], [bend, terminal]]
    base = lattice_model(dict(cfg, probe_radius_nm=radius), vacant_sites(routes), INPUT)
    spacing = Fraction(cfg['spacing_nm'])
    caps = {point([v * spacing for v in p]) for p in cfg['cap_sites_lattice']}
    small = Fraction(cfg['cap_radius_nm'])
    return replace(
        base,
        atoms=tuple(
            replace(a, radius=small) if a.center in caps else a for a in base.atoms
        ),
    )


@attributed('dfnd', route='benchlab')
def observe(state: str, *, backend: Literal['python', 'rust']) -> dict:
    """Apply the previously calibrated rule using only unlabeled graph observations."""
    cfg = config()
    archived = (CASE / 'neck_predictions_v1.json.gz').read_bytes()
    if sha256(archived).hexdigest() != cfg['calibration_predictions_sha256']:
        raise ValueError('Changed straight-arm calibration')
    calibration = json.loads(gzip.decompress(archived))['calibration']
    radii = cfg['probe_radii_nm']
    row = _observe_model(model(state, radii[0]), radii, backend=backend)
    if row['status'] == 'selected':
        _classify(row, calibration)
    return row


def predict() -> dict:
    """Compare both strict backends before receiving any physical scores."""
    cfg = config()
    states = {}
    for state in cfg['east_elbows_lattice']:
        py = observe(state, backend='python')
        rs = observe(state, backend='rust')
        receipts = dict(
            python=py.pop('scientific_attribution', None),
            rust=rs.pop('scientific_attribution', None),
        )
        if py != rs:
            raise ValueError(f'Native graph predictions differ on {state}')
        states[state] = dict(py, scientific_attribution=receipts)
    return dict(
        schema='topomt.benchlab.four-window-elbow.predictions/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        states=states,
        calibration_predictions_sha256=cfg['calibration_predictions_sha256'],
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
