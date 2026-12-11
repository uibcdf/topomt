"""Test a common chamber boundary across arms with staggered closures."""

import argparse
import gzip
import json
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_arm_reference import H
from devtools.benchlab.chamber_boundary_sections import (
    DIRECTIONS,
    _radius_bracket,
    profile,
    section_fits,
)
from devtools.benchlab.chamber_closure_order import CASE as PREVIOUS
from devtools.benchlab.chamber_closure_order import PRIOR_REFERENCE
from devtools.benchlab.chamber_minimum_refinement import Interval, _measure_grid
from devtools.benchlab.chamber_radius_boundaries import CASE as PARENT
from devtools.benchlab.chamber_radius_boundaries import INPUT as PARENT_INPUT
from devtools.benchlab.chamber_radius_boundaries import (
    _blocking_sections,
    _native_locations,
    _positions,
    _state,
    wide_window_model,
)
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest

CASE = PARENT.parent / 'chamber_with_staggered_arm_closures'
INPUT = '3dad61e4fcda8031caf8a102f4455e24240ee3539cf223031e5a948011d8104b'
PROTOCOL = 'a81939c7d810e7e219f0766e5de1532195df1b57f13077f1e1b42cb983de4f1d'
RESTRICTION = 'c80953cc895ae86c1a6c4b696d95122ce8009c3fb180a0e315149a7b2ae20920'
CLOSURE_ORDER = 'ecba958e41b1dfe47cc1143d95830e9b8978889e64d2a3f6b887623d3393a53e'
OFFSET_REFERENCE = '3fb1711b5bc8afd9dd36a0a33b22055d007933fc3f45a089f174e75dffc40670'


def _config() -> dict:
    raw = (CASE / 'input_v1.json').read_bytes()
    cfg = json.loads(raw)
    if sha256(raw).hexdigest() != INPUT or cfg['parent_input_sha256'] != PARENT_INPUT:
        raise ValueError('The staggered chamber geometry has changed')
    if sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The multi-arm protocol has changed')
    return cfg


def reserve(*, tighter_north: bool = False) -> Model:
    """Widen the north interior and append a copy of the north hull collar."""
    cfg = _config()
    base = wide_window_model()
    box = base.domain
    if not isinstance(box, Box):
        raise ValueError('The reserve requires the registered box hull')
    y, far, radius = (
        Fraction(cfg[k])
        for k in ('north_inner_plane_nm', 'north_new_hull_nm', 'north_cap_radius_nm')
    )
    caps = {point((0, y, z)) for z in (-H, H)}
    if tighter_north:
        raw = (CASE / 'north_restriction_v1.json').read_bytes()
        edit = json.loads(raw)
        if (
            sha256(raw).hexdigest() != RESTRICTION
            or edit['parent_input_sha256'] != INPUT
        ):
            raise ValueError('The matched north restriction has changed')
        radius = Fraction(edit['north_cap_radius_nm'])
    collar = [a for a in base.atoms if a.center[1] == box.upper[1]]
    if not caps <= {a.center for a in base.atoms} or not collar or far <= box.upper[1]:
        raise ValueError('The north arm requires both cap atoms and an extended collar')
    atoms = tuple(
        replace(a, radius=radius) if a.center in caps else a for a in base.atoms
    )
    start = max(a.source_id for a in atoms) + 1
    extra = tuple(
        replace(a, source_id=i, center=point((a.center[0], far, a.center[2])))
        for i, a in enumerate(collar, start)
    )
    return replace(
        base,
        source_sha256=RESTRICTION if tighter_north else INPUT,
        atoms=atoms + extra,
        domain=Box(box.lower, point((box.upper[0], far, box.upper[2]))),
    )


def _axis_point(axis: int, value: Fraction) -> Point:
    coords = [Fraction()] * 3
    coords[axis] = value
    return point(coords)


def _plane(box: Box, axis: int, value: Fraction) -> tuple[Point, ...]:
    other = [i for i in range(3) if i != axis]
    vertices = []
    for a, b in (
        (box.lower, box.lower),
        (box.upper, box.lower),
        (box.upper, box.upper),
        (box.lower, box.upper),
    ):
        coords = list(_axis_point(axis, value))
        coords[other[0]], coords[other[1]] = a[other[0]], b[other[1]]
        vertices.append(point(coords))
    return tuple(vertices)


def _signature(locations: dict) -> tuple:
    groups: dict[int | str, list[str]] = defaultdict(list)
    excluded, unresolved = [], []
    for name, loc in locations.items():
        if not loc['free']:
            excluded.append(name)
        elif loc['region'] is None:
            unresolved.append(name)
        else:
            groups[loc['region']].append(name)
    return sorted(map(sorted, groups.values())), sorted(excluded), sorted(unresolved)


def _anchors(domain: Box, intervals: dict[str, list[Interval]]) -> dict[str, Point]:
    points = {'center': point((0, 0, 0))}
    for name, (axis, sign) in DIRECTIONS.items():
        end = domain.upper[axis] if sign > 0 else -domain.lower[axis]
        limits = intervals[name]
        spans = [(high, low) for (_, high), (low, _) in pairwise(limits + [(end, end)])]
        if not limits or any(a >= b for a, b in spans):
            raise ValueError(f'The station refinement did not resolve {name} spans')
        for i, (lo, hi) in enumerate(spans, 1):
            points[f'{name}_{i}'] = _axis_point(axis, sign * (lo + hi) / 2)
        points[f'{name}_mouth'] = _axis_point(axis, sign * end)
    return points


def _arm_choices(locations: dict, coverage: dict) -> dict:
    core = locations['center']
    result = {}
    for name, covered in coverage.items():
        locs = [core, *(locations[f'{name}_{i}'] for i in range(1, len(covered) + 1))]
        evidence = _blocking_sections([_state(loc, core) for loc in locs], covered)
        result[name] = evidence[0] if len(evidence) == 1 else None
    return result


def predict(*, tighter_north: bool = False) -> dict:
    """Measure all four candidate arms without reading their expected windows."""
    cfg = _config()
    source = reserve(tighter_north=tighter_north)
    box = source.domain
    if not isinstance(box, Box):
        raise ValueError('The candidate scan requires the box hull')
    refined = _measure_grid(source, H, profile(source, H))
    intervals = {name: _positions(row['minima']) for name, row in refined.items()}
    anchors = _anchors(box, intervals)
    cuts = {}
    for label, radius in {'open': str(source.probe), **cfg['probe_cuts_nm']}.items():
        use = replace(source, probe=Fraction(radius))
        coverage = {
            name: [
                not section_fits(use, _plane(box, axis, sign * (lo + hi) / 2))
                for lo, hi in intervals[name]
            ]
            for name, (axis, sign) in DIRECTIONS.items()
        }
        native = _native_locations(use, anchors)
        cuts[label] = dict(
            probe_nm=radius,
            model_sha256=use.digest,
            native=native,
            coverage=coverage,
            choices=_arm_choices(native['locations'], coverage),
        )
    return dict(
        schema='topomt.benchlab.staggered-arm-closures.predictions/1',
        protocol_sha256=PROTOCOL,
        model_sha256=source.digest,
        intervals_nm={
            name: [[str(a), str(b)] for a, b in values]
            for name, values in intervals.items()
        },
        anchors_nm={name: list(map(str, xyz)) for name, xyz in anchors.items()},
        cuts=cuts,
    )


def _control_scores() -> dict:
    saved = _read(PREVIOUS / 'measurements_v1.json.gz', CLOSURE_ORDER)['cases']
    prior = _read(PARENT / 'evaluation_v1.json.gz', PRIOR_REFERENCE)['cases']
    offset = _read(PREVIOUS / 'offset_reference_v1.json.gz', OFFSET_REFERENCE)
    targets = {k: r['expected_window_nm'] for k, r in prior.items()}
    targets['offset'] = offset['independent']['expected_window_nm']
    return {
        name: dict(
            expected_nm=targets[name],
            earliest_nm=[
                row['sections'][i]['distance_nm'] for i in row['first_closures']
            ],
        )
        for name, row in saved.items()
    }


def _span_receipt(
    cut: Model, anchor: Point, axis: int, interval: Interval, topology: dict, label: str
) -> dict:
    lo, hi = ([-H / 2] * 3, [H / 2] * 3)
    lo[axis], hi[axis] = interval
    sleeve = Box(point(lo), point(hi))
    clip = _measure(
        replace(cut, domain=sleeve),
        {label: anchor},
        VolumeRequest(absolute_nm3=Fraction(1, 10**9)),
    )
    region_id = clip['locations'][label]['region']
    volumes = [c['volume_nm3'] for c in clip['components'] if c['id'] == region_id]
    return dict(
        support_nm=[list(map(str, xyz)) for xyz in (sleeve.lower, sleeve.upper)],
        hull_anchor=topology['locations'][label],
        center=topology['locations']['center'],
        anchor_component_volume_nm3=volumes[0] if len(volumes) == 1 else None,
        sleeve=clip,
    )


def evaluate(path: Path, *, tighter_north: bool = False) -> dict:
    """Check the all-atom topology and the common-radius counterexample."""
    cfg = _config()
    source = reserve(tighter_north=tighter_north)
    raw = path.read_bytes()
    saved = json.loads(gzip.decompress(raw))
    if saved['model_sha256'] != source.digest or saved['protocol_sha256'] != PROTOCOL:
        raise ValueError('Predictions must use the same model and protocol')
    hull = source.domain
    if not isinstance(hull, Box):
        raise ValueError('The independent comparison requires the registered hull')
    expected = {name: Fraction(x) for name, x in cfg['window_locations_nm'].items()}
    chamber = Box(
        point((-expected['west'], -expected['south'], hull.lower[2])),
        point((expected['east'], expected['north'], hull.upper[2])),
    )
    anchors = {
        name: point(list(map(Fraction, values)))
        for name, values in saved['anchors_nm'].items()
    }
    apertures = {
        name: _axis_point(axis, sign * expected[name])
        for name, (axis, sign) in DIRECTIONS.items()
    }
    central = _measure(
        replace(source, domain=chamber), {'center': anchors['center'], **apertures}
    )

    rows = {}
    for label, value in saved['cuts'].items():
        cut = replace(source, probe=Fraction(value['probe_nm']))
        if cut.digest != value['model_sha256']:
            raise ValueError('The cut must be received at the original radius')
        checked = _measure(cut, anchors)
        native = value['native']
        signature = _signature(checked['locations'])
        agree = (
            not signature[2]
            and signature == _signature(native['locations'])
            and sorted(map(len, checked['incidence'].values())) == native['incidence']
        )
        choices = _arm_choices(checked['locations'], value['coverage'])
        matches: dict[str, bool | None] = {}
        for name, choice in choices.items():
            if choice is None:
                matches[name] = None
            else:
                lo, hi = map(Fraction, saved['intervals_nm'][name][choice['index']])
                matches[name] = lo <= expected[name] <= hi
        center_id = checked['locations']['center']['region']
        rows[label] = dict(
            topology=checked,
            native_agrees=agree,
            center_openings=len(checked['incidence'][center_id]) if center_id else None,
            choices=choices,
            window_matches=matches,
        )

    bound = replace(source, probe=Fraction(cfg['probe_cuts_nm']['bound']))
    north_inner = Fraction(cfg['north_inner_plane_nm'])
    east_tip = _axis_point(0, expected['east'] + H / 2)
    north_tip = _axis_point(1, (north_inner + expected['north']) / 2)
    if east_tip != anchors['east_1'] or north_tip != anchors['north_1']:
        raise ValueError(
            'The independently defined span witnesses differ from the scan'
        )
    east_path = segment_is_free(bound, anchors['center'], east_tip)
    north_section = _plane(hull, 1, north_inner)
    north_block = not section_fits(bound, north_section)
    thresholds = {}
    for name, section in (
        ('east_window', _plane(hull, 0, expected['east'])),
        ('north_inner', north_section),
    ):
        radius = _radius_bracket(source, section)
        thresholds[name] = list(map(str, radius)) if radius is not None else None
    spans = {}
    for label, arm, axis, interval in (
        ('mouth_loss', 'east', 0, (expected['east'], expected['east'] + H)),
        ('late', 'north', 1, (north_inner, expected['north'])),
    ):
        cut = replace(source, probe=Fraction(cfg['probe_cuts_nm'][label]))
        name = f'{arm}_1'
        spans[arm] = _span_receipt(
            cut, anchors[name], axis, interval, rows[label]['topology'], name
        )

    return dict(
        schema='topomt.benchlab.staggered-arm-closures.reference/1',
        predictions_sha256=sha256(raw).hexdigest(),
        expected_nm=cfg['window_locations_nm'],
        controls=_control_scores(),
        open_chamber=central,
        cuts=rows,
        radius_bound=dict(
            probe_nm=str(bound.probe),
            east_path_free=east_path,
            north_inner_covered=north_block,
            section_closure_nm=thresholds,
        ),
        spans=spans,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    stage = parser.add_mutually_exclusive_group()
    stage.add_argument('--reference', type=Path)
    stage.add_argument('--model', action='store_true')
    parser.add_argument('--tighter-north', action='store_true')
    args = parser.parse_args()
    if args.model:
        model = reserve(tighter_north=args.tighter_north).to_record()
        args.output.write_text(json.dumps(model, indent=1, sort_keys=True) + '\n')
    else:
        _write(
            args.output,
            evaluate(args.reference, tighter_north=args.tighter_north)
            if args.reference
            else predict(tighter_north=args.tighter_north),
        )
