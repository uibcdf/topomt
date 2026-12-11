"""Predict a held-out chamber with two independently displaced windows."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

from devtools.benchlab import closing_connection_refinement, closing_connections
from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.component_scoped_lineage import _both
from devtools.benchlab.four_window_chamber_reference import CASE as PARENT_CASE
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.neck_control_predictions import INPUT as PARENT_INPUT
from devtools.benchlab.neck_control_predictions import model as parent_model
from devtools.benchlab.offset_window import _move_ring
from devtools.reference_validator.model import Model, point

CASE = PARENT_CASE.parent / 'chamber_with_two_offset_windows'
INPUT = 'c9bb0e717e5c1baf64aff084c09a5a87bf269a2e79cfeb18cc634e00dc0dfb40'
PROTOCOL = 'a6dd180f3b4e13a37e6f815c4b9e54b6543c42aafe43360353753922d58453fa'


def config() -> dict:
    """Verify the registered source, parent and experiment."""
    raw = (CASE / 'input_v1.json').read_bytes()
    cfg = json.loads(raw)
    if (
        sha256(raw).hexdigest() != INPUT
        or sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL
        or cfg['parent_input_sha256'] != PARENT_INPUT
    ):
        raise ValueError('The held-out chamber inputs have changed')
    return cfg


def model(radius: float) -> Model:
    """Build the exact two-window fixture, preserving its parent source IDs."""
    cfg = config()
    h = Fraction(cfg['spacing_nm'])
    base = parent_model(cfg['parent_state'], radius)
    edit = cfg['radius_change']
    site = point([h * i for i in edit['original_lattice_site']])
    if sum(a.center == site for a in base.atoms) != 1:
        raise ValueError('The registered radius change needs one parent atom')
    source = replace(
        base,
        atoms=tuple(
            replace(a, radius=Fraction(edit['radius_nm'])) if a.center == site else a
            for a in base.atoms
        ),
    )
    for name, x in [('east', 1), ('west', -1)]:
        sites = [(x, y, z) for y, z in product((-1, 0, 1), repeat=2) if y or z]
        delta = float(Fraction(cfg['offsets_y_in_lattice_units'][name]))
        source = _move_ring(
            source,
            dict(spacing_nm=cfg['spacing_nm'], gate_sites_lattice=sites),
            [0, delta, 0],
            INPUT,
        )
    return source


def predict() -> dict:
    """Apply the frozen calibration and complete adaptive procedure without a box score."""
    cfg = config()
    radii = cfg['probe_radii_nm']
    source = model(radii[0])
    if source.to_record() != json.loads((CASE / 'model_v1.json').read_bytes()):
        raise ValueError(
            'The native model must match the registered coordinates and radii'
        )
    calibration = _read(
        'neck_predictions_v1.json.gz', cfg['calibration_predictions_sha256']
    )
    baseline = _both(source, radii, calibration['calibration'])
    output = dict(
        schema='topomt.benchlab.two-offset-windows.predictions/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        sweep_protocol_sha256=closing_connections.PROTOCOL,
        refinement_protocol_sha256=closing_connection_refinement.PROTOCOL,
        baseline=baseline,
        status=baseline['status'],
    )
    if baseline['status'] != 'selected':
        return output
    python = closing_connections._observe(source, baseline, backend='python')
    rust = closing_connections._observe(source, baseline, backend='rust')
    receipts = dict(
        python=python.pop('scientific_attribution', None),
        rust=rust.pop('scientific_attribution', None),
    )
    if python != rust:
        return dict(
            output, status='backend_disagreement', sweep=dict(python=python, rust=rust)
        )
    coarse = dict(python, scientific_attribution=receipts)
    refined = closing_connection_refinement.refine_case(source, baseline, coarse)
    return dict(output, status=refined['status'], sweep=coarse, refined=refined)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--model', action='store_true')
    args = parser.parse_args()
    if args.model:
        record = model(config()['probe_radii_nm'][0]).to_record()
        args.output.write_text(json.dumps(record, indent=1, sort_keys=True) + '\n')
    else:
        _write(args.output, predict())
