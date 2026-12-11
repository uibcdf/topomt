"""Measure candidate section areas against a verified terminal-sleeve mean."""

import argparse
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.adjacent_chamber_necks import (
    AREA_CASE,
    AREA_PREDICTIONS,
    adjacent_model,
)
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_boundary_area import area_bounds
from devtools.benchlab.chamber_boundary_sections import _rectangle, serial_model
from devtools.benchlab.chamber_minimum_refinement import ADJACENT_CASE, shifted_model
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.neck_control_predictions import model as control_model
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.volume_request import VolumeRequest

REFERENCE = '1dceb5a365e59a2c07e545c7df91cbfaf8bec643e699ea3ac0ed3058fb2b5306'
WIDTH_PROTOCOL = 'c942f70fab158df6e08e5af91b5d41b0fccb64077d8d5bd7622ac5da3a1eabe3'


def _relation(
    section: tuple[Fraction, Fraction], mean: tuple[Fraction, Fraction]
) -> str:
    if section[0] > mean[1]:
        return 'wider_than_arm'
    if section[1] <= mean[0]:
        return 'at_most_arm_width'
    return 'overlapping_bounds'


def _measure_arm(source: Model, h: Fraction, positions: list[Fraction]) -> dict:
    if not isinstance(source.domain, Box):
        raise ValueError('Arm width requires the registered box model')
    end = source.domain.upper[0]
    half = h / 2
    sleeve = Box(point((end - h, -half, -half)), point((end, half, half)))
    receipt = _measure(
        replace(source, domain=sleeve),
        {},
        VolumeRequest(absolute_nm3=Fraction(1, 10**9)),
    )
    lower, upper = map(Fraction, receipt['volume_nm3'])
    mean = lower / h, upper / h
    sections = []
    for x in positions:
        area = area_bounds(source, _rectangle(0, x, half, half))
        sections.append(
            dict(
                position_nm=str(x),
                area_nm2=list(map(str, area)),
                relation=_relation(area, mean),
            )
        )
    return dict(
        model_sha256=source.digest,
        terminal_start_nm=str(end - h),
        terminal_end_nm=str(end),
        mean_area_nm2=list(map(str, mean)),
        checked_volume=receipt,
        sections=sections,
    )


def measure(reference_path: Path) -> dict:
    """Compare the fixed experimental sections without fitting a ratio threshold."""
    if (
        sha256((ADJACENT_CASE / 'sustained_width_protocol.md').read_bytes()).hexdigest()
        != WIDTH_PROTOCOL
    ):
        raise ValueError('The sustained width protocol changed')
    ref = _read(reference_path, REFERENCE)
    h = Fraction(1, 4)
    moved = _read(AREA_CASE / 'predictions_v1.json.gz', AREA_PREDICTIONS)['cases'][
        'moved_neck'
    ]
    source = control_model('moved_neck', 0.09375)
    if source.digest != moved['model_sha256']:
        raise ValueError('The moved control no longer matches its saved input')
    positions = [Fraction(p) for p in moved['arms']['east']['minima'][:2]]
    observations = {'moved': _measure_arm(source, h, positions)}
    for name, model in (
        ('serial', serial_model()),
        ('adjacent', adjacent_model()),
        ('shifted', shifted_model(h)),
    ):
        positions = [
            Fraction(t['distance_nm'])
            for t in ref['cases'][name]['targets']['east'][:2]
        ]
        observations[name] = _measure_arm(model, h, positions)
    return dict(
        schema='topomt.benchlab.chamber-arm-width/1',
        protocol_sha256=WIDTH_PROTOCOL,
        minima_reference_sha256=REFERENCE,
        moved_scan_sha256=AREA_PREDICTIONS,
        cases=observations,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, measure(args.reference))
