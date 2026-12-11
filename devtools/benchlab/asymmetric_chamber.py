"""Transfer a calibrated cross-section rule to a reserved asymmetric chamber."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

from devtools.benchlab.chamber_boundary_area import (
    SECTIONS_SHA256,
    measure_arm,
)
from devtools.benchlab.chamber_boundary_reference import _native
from devtools.benchlab.chamber_boundary_sections import CASE as SERIAL_CASE
from devtools.benchlab.chamber_boundary_sections import (
    DIRECTIONS,
    profile,
    serial_model,
)
from devtools.benchlab.chamber_boundary_sections import INPUT as SERIAL_INPUT
from devtools.benchlab.elbow_evaluation import _four_distinct
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.offset_window import _move_ring
from devtools.benchlab.offset_window_evaluation import _center_mouths
from devtools.benchlab.whole_region_limit import _case_limit
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest

CASE = SERIAL_CASE.parent / 'chamber_with_asymmetric_necks'
INPUT = '75ff2c20751e699c6ea90b6f6da8d57d537e8a9197798a64d8ed1de483a04e40'
PROTOCOL = '79e508f296ad4de3159fe31c9898b7a74a2ba6c21a8d1270a65368344a5c72ec'
CONTROL_AREA = '995496e6f6bb6d4e1b63a907cd8d1a7ec71d9e2d52bc2597749a2f74bd88217a'
CONTROL_TARGETS = '9b0384d5c8d8f9f7cedc187924ed865d10145e5e1e7a88844aae508aa9fa14c8'


def config() -> dict:
    """Read the independently registered model and selection protocol."""
    raw = (CASE / 'input_v1.json').read_bytes()
    cfg = json.loads(raw)
    if sha256(raw).hexdigest() != INPUT or cfg['parent_input_sha256'] != SERIAL_INPUT:
        raise ValueError('The reserved input differs from its registration')
    if sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The area protocol differs from its registration')
    return cfg


def asymmetric_model() -> Model:
    """Widen the first west section and shift the ring on the second plane."""
    cfg = config()
    h = Fraction(cfg['spacing_nm'])
    model = serial_model()
    if model.probe != Fraction(cfg['probe_nm']):
        raise ValueError('The reserved probe must match the parent study')
    radii = {
        point([h * v for v in a['site']]): Fraction(a['radius'])
        for a in cfg['radius_changes_nm']
    }
    if not radii.keys() <= {a.center for a in model.atoms}:
        raise ValueError('Missing atoms in the first west section')
    model = replace(
        model,
        atoms=tuple(
            replace(a, radius=radii[a.center]) if a.center in radii else a
            for a in model.atoms
        ),
    )
    plane = cfg['west_ring_plane_lattice']
    sites = [(plane, y, z) for y, z in product((-1, 0, 1), repeat=2) if y or z]
    return _move_ring(
        model,
        dict(spacing_nm=h, gate_sites_lattice=sites),
        [0, float(Fraction(cfg['west_ring_y_shift_lattice'])), 0],
        INPUT,
    )


def _pick_boundary(
    areas: list[tuple[Fraction, Fraction]],
) -> tuple[int | None, str, list[int]]:
    skipped = []
    for index, ((lo, hi), (next_lo, next_hi)) in enumerate(pairwise(areas)):
        if lo > 2 * next_hi:
            skipped.append(index)
        elif hi <= 2 * next_lo:
            return index, 'area_supported', skipped
        else:
            return None, 'ambiguous_area', skipped
    if areas:
        return len(areas) - 1, 'clearance_only', skipped
    return None, 'no_radius_minimum', skipped


def _choose_arm(radius_arm: dict, area_arm: dict) -> dict:
    radii, areas = radius_arm['samples'], area_arm['samples']
    for radial, area in zip(radii, areas, strict=True):
        if radial['distance_nm'] != area['distance_nm']:
            raise ValueError('Area and radius must use the same stations')
    record = dict(
        samples=[dict(r, **a) for r, a in zip(radii, areas, strict=True)],
        first_radius_nm=radius_arm.get('proximal_nm'),
    )
    if radius_arm['status'] != 'measured' or any(
        a['free_sections'] != 1 for a in areas
    ):
        return dict(record, status='unresolved_section', selected_nm=None)
    r = [tuple(map(Fraction, v['radius_nm'])) for v in radii]
    minima = [
        a
        for i, a in enumerate(areas)
        if 0 < i < len(r) - 1 and r[i][1] < min(r[i - 1][0], r[i + 1][0])
    ]
    supports = [
        (Fraction(a['area_nm2'][0]), Fraction(a['area_nm2'][1])) for a in minima
    ]
    selected, state, skipped = _pick_boundary(supports)
    return dict(
        record,
        status=state,
        minima=[a['distance_nm'] for a in minima],
        skipped=[minima[i]['distance_nm'] for i in skipped],
        selected_nm=minima[selected]['distance_nm'] if selected is not None else None,
    )


def _read(path: Path, digest: str) -> dict:
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f'Unexpected archive digest for {path.name}')
    return json.loads(gzip.decompress(raw))


def predict(controls_path: Path) -> dict:
    """Run the frozen area rule without using the registered target planes."""
    cfg = config()
    h = Fraction(cfg['spacing_nm'])
    radii = _read(SERIAL_CASE / 'sections_v1.json.gz', SECTIONS_SHA256)
    controls = _read(controls_path, CONTROL_AREA)
    cases = {}
    for name, row in controls['cases'].items():
        radial = radii['cases'][name]
        if radial['model_sha256'] != row['model_sha256']:
            raise ValueError('A control model differs between the scans')
        cases[name] = dict(
            model_sha256=row['model_sha256'],
            arms={
                k: _choose_arm(radial['arms'][k], row['arms'][k]) for k in DIRECTIONS
            },
        )
    source = asymmetric_model()
    radius = profile(source, h)
    measured = {
        name: _choose_arm(
            arm,
            measure_arm(
                source, name, [Fraction(s['distance_nm']) for s in arm['samples']], h
            ),
        )
        for name, arm in radius.items()
    }
    cases['asymmetric_necks'] = dict(model_sha256=source.digest, arms=measured)
    return dict(
        schema='topomt.benchlab.chamber-boundary.area-predictions/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        control_areas_sha256=CONTROL_AREA,
        cases=cases,
    )


def _score(arms: dict, expected: dict) -> dict:
    scores = {}
    for name, arm in arms.items():
        target = expected[name]
        selections = {}
        for label, key in (
            ('area', 'selected_nm'),
            ('first_radius', 'first_radius_nm'),
        ):
            distance = arm[key]
            error = str(Fraction(distance) - target) if distance is not None else None
            selections[label] = dict(distance_nm=distance, error_nm=error)
        scores[name] = dict(expected_nm=str(target), selections=selections)
    return scores


def _reference(source: Model) -> tuple[dict, dict]:
    cfg = config()
    h = Fraction(cfg['spacing_nm'])
    box = Box(*(point([v * h for v in p]) for p in cfg['reference_bounds_lattice']))
    _, tips, windows = landmarks('long_arm', source)
    windows['west'] = point(
        (box.lower[0], Fraction(cfg['west_ring_y_shift_lattice']) * h, 0)
    )
    paths = {
        k: all(
            segment_is_free(source, start, end)
            for start, end in pairwise((tips['center'], windows[k], tips[k]))
        )
        for k in DIRECTIONS
    }
    budget = VolumeRequest(absolute_nm3=Fraction(1, 10**9))
    central = _measure(replace(source, domain=box), windows, budget)
    hull = _measure(source, tips, budget)
    native = _native(source, tips)
    qualified = all(paths.values()) and _four_distinct(central) and _center_mouths(hull)
    matched = native['center_reaches_all_mouths'] and sorted(
        native['openings']
    ) == sorted(map(len, hull['incidence'].values()))
    native_prediction = dict(
        cuts=[dict(result_key=native['result_key'])],
        open_component_id=native['component_id'],
    )
    region_limit = (
        _case_limit(
            source,
            native_prediction,
            dict(hull=hull, central=central),
            {},
            methods=(),
            bound_crossing=True,
            section=box,
        )
        if qualified and matched
        else None
    )
    planes = {k: abs(windows[k][axis]) for k, (axis, _) in DIRECTIONS.items()}
    return dict(
        qualified_geometry=qualified,
        native_agrees=matched,
        center_to_mouth_paths=paths,
        central=central,
        hull=hull,
        dfnd=native,
        whole_region_limit=region_limit,
    ), planes


def evaluate(predictions: Path) -> dict:
    """Check the reserved physical model and receive the frozen predictions."""
    raw = predictions.read_bytes()
    predicted = json.loads(gzip.decompress(raw))
    if (
        predicted['input_sha256'],
        predicted['protocol_sha256'],
        predicted['control_areas_sha256'],
    ) != (INPUT, PROTOCOL, CONTROL_AREA):
        raise ValueError('The area prediction does not use the registered study')
    targets = _read(SERIAL_CASE / 'reference_v1.json.gz', CONTROL_TARGETS)['comparison']
    cases = predicted['cases']
    controls = {
        name: _score(
            cases[name]['arms'],
            {k: Fraction(a['reference_nm']) for k, a in row.items()},
        )
        for name, row in targets.items()
    }
    source = asymmetric_model()
    reserved = cases['asymmetric_necks']
    if source.digest != reserved['model_sha256']:
        raise ValueError('The prediction and physical reference use different models')
    receipt, planes = _reference(source)
    return dict(
        schema='topomt.benchlab.chamber-boundary.area-reference/1',
        predictions_sha256=sha256(raw).hexdigest(),
        controls=controls,
        held_out=dict(receipt, comparison=_score(reserved['arms'], planes)),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--controls', type=Path)
    inputs.add_argument('--reference', type=Path)
    inputs.add_argument('--model', action='store_true')
    args = parser.parse_args()
    if args.model:
        args.output.write_text(
            json.dumps(asymmetric_model().to_record(), indent=1, sort_keys=True) + '\n'
        )
    else:
        _write(
            args.output,
            evaluate(args.reference) if args.reference else predict(args.controls),
        )
