"""Measure chamber-arm closure events and conservative local volume bounds."""

import argparse
import json
from collections.abc import Sequence
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_arm_reference import H
from devtools.benchlab.chamber_boundary_area import area_bounds, area_bounds_over_slab
from devtools.benchlab.chamber_boundary_reference import _serial_landmarks
from devtools.benchlab.chamber_boundary_sections import (
    RADIUS_LIMIT,
    RADIUS_WIDTH,
    _radius_bracket,
    _rectangle,
    profile,
    section_fits,
)
from devtools.benchlab.chamber_longitudinal_profile import _mean
from devtools.benchlab.chamber_minimum_refinement import Interval, _measure_grid
from devtools.benchlab.chamber_radius_boundaries import CASE as PARENT
from devtools.benchlab.chamber_radius_boundaries import INPUT as PARENT_INPUT
from devtools.benchlab.chamber_radius_boundaries import (
    _covered,
    _evaluate_case,
    _models,
    _native_locations,
    _positions,
    _reach_record,
    _witnesses,
    wide_window_model,
)
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free

CASE = PARENT.parent / 'chamber_with_laterally_offset_window'
INPUT = 'e388ae5cbcf52f67d8c9330978cd60b3871ff8d32a62df87c60e66b94e3cd4c1'
PROTOCOL = '94f54ca8a15f45ccacd8f0ddee00e7a23f8eb26d7df3eda63acc1f125b7c7fe0'
PRIOR_CUTS = 'b975949f5f71fafcd250550f007f1162fa22a910d59652b646ef85e875dca818'
PRIOR_REFERENCE = 'b4bb3ca0cf7482c30b1fce3edd9541de152198c9207aa2e50b4b90f850f5702a'
SLABS = 32
CROSS_SECTION_DEPTH = 7


def _config() -> dict:
    raw = (CASE / 'input_v1.json').read_bytes()
    cfg = json.loads(raw)
    if sha256(raw).hexdigest() != INPUT or cfg['parent_input_sha256'] != PARENT_INPUT:
        raise ValueError('The offset-window input changed')
    if sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The closure-order protocol changed')
    return cfg


def offset_model() -> Model:
    """Translate the four cardinal wall atoms at the proximal east window."""
    cfg = _config()
    base = wide_window_model()
    x, dy = (Fraction(cfg[key]) for key in ('east_window_nm', 'cardinal_y_shift_nm'))
    sites = {point((x, u * H, v * H)) for u, v in ((-1, 0), (1, 0), (0, -1), (0, 1))}
    if not sites <= {a.center for a in base.atoms}:
        raise ValueError('The offset window requires four cardinal atoms')
    return replace(
        base,
        source_sha256=INPUT,
        atoms=tuple(
            replace(a, center=point((x, a.center[1] + dy, a.center[2])))
            if a.center in sites
            else a
            for a in base.atoms
        ),
    )


def _possible_first(intervals: Sequence[Interval | None]) -> list[int] | None:
    bounds = [v for v in intervals if v is not None]
    if len(bounds) != len(intervals):
        return None
    upper = min((b for _, b in bounds), default=Fraction())
    return [i for i, (a, _) in enumerate(bounds) if a <= upper]


def _contact(source: Model, a: Point, b: Point) -> Interval | None:
    lo, hi = source.probe, RADIUS_LIMIT
    if not segment_is_free(source, a, b) or segment_is_free(
        replace(source, probe=hi), a, b
    ):
        return None
    while hi - lo > RADIUS_WIDTH:
        mid = (lo + hi) / 2
        if segment_is_free(replace(source, probe=mid), a, b):
            lo = mid
        else:
            hi = mid
    return lo, hi


def _span_volume(source: Model, start: Fraction, end: Fraction) -> Interval:
    if end <= start:
        raise ValueError('The sleeve volume requires a positive axial length')
    step = (end - start) / SLABS
    lower = upper = Fraction()
    for i in range(SLABS):
        interval = (start + i * step, start + (i + 1) * step)
        lo, hi = area_bounds_over_slab(
            source, 0, interval, H / 2, depth=CROSS_SECTION_DEPTH
        )
        lower += lo * step
        upper += hi * step
    return lower, upper


def _values(bounds: Interval | None) -> list[str] | None:
    return list(map(str, bounds)) if bounds is not None else None


def _offset_intervals(source: Model) -> list[Interval]:
    samples = profile(source, H)['east']
    return _positions(_measure_grid(source, H, {'east': samples})['east']['minima'])


def _measure_arm(source: Model, intervals: list[Interval], lateral: Fraction) -> dict:
    box = source.domain
    if not isinstance(box, Box) or box.lower[1:] != tuple(-v for v in box.upper[1:]):
        raise ValueError('The measurement requires a transversely symmetric box hull')
    stations = [(a + b) / 2 for a, b in intervals]
    witnesses = _witnesses(source, intervals)
    spans = list(witnesses.values())[:-1]
    cut = replace(source, probe=lateral)
    events = []
    closures = []
    open_areas = []
    for i, (x, (p, q)) in enumerate(zip(stations, pairwise(spans), strict=True)):
        section = _rectangle(0, x, *box.upper[1:])
        closing = _radius_bracket(source, section)
        closures.append(closing)
        open_area = area_bounds(source, section)
        open_areas.append(open_area)
        cut_area = (
            area_bounds(cut, section)
            if section_fits(cut, section)
            else (Fraction(),) * 2
        )
        events.append(
            dict(
                distance_nm=str(x),
                interval_nm=_values(intervals[i]),
                section_closure_nm=_values(closing),
                segment_contact_nm=_values(_contact(source, p, q)),
                open_area_nm2=_values(open_area),
                lateral_area_nm2=_values(cut_area),
            )
        )
    return dict(
        model_sha256=source.digest,
        witness_positions_nm={k: list(map(str, p)) for k, p in witnesses.items()},
        sections=events,
        first_closures=_possible_first(closures),
        smallest_open_sections=_possible_first(open_areas),
        spans=[
            dict(
                interval_nm=_values((a, b)),
                open_volume_nm3=_values(_span_volume(source, a, b)),
                lateral_volume_nm3=_values(_span_volume(cut, a, b)),
            )
            for a, b in pairwise([Fraction(), *stations, box.upper[0]])
        ],
    )


def study(selected: str | None = None) -> dict:
    """Measure the archived cases and independently refine the offset stations."""
    cfg = _config()
    prior = _read(PARENT / 'predictions_v1.json.gz', PRIOR_CUTS)['cases']
    models = dict(_models(), offset=offset_model())
    rows = {}
    for name, source in models.items():
        if selected is not None and name != selected:
            continue
        if name == 'offset':
            intervals = _offset_intervals(source)
        else:
            if source.digest != prior[name]['model_sha256']:
                raise ValueError('Expected the original arm geometry and probe')
            intervals = [
                (Fraction(a), Fraction(b)) for a, b in prior[name]['intervals_nm']
            ]
        rows[name] = _measure_arm(source, intervals, Fraction(cfg['lateral_probe_nm']))
    return dict(
        schema='topomt.benchlab.chamber-closure-order/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        prior_cuts_sha256=PRIOR_CUTS,
        prior_reference_sha256=PRIOR_REFERENCE,
        cases=rows,
    )


def offset_reference() -> dict:
    """Verify reserve topology and the off-axis path with independent predicates."""
    cfg = _config()
    model = offset_model()
    x, shift, lateral, late = (
        Fraction(cfg[k])
        for k in (
            'east_window_nm',
            'cardinal_y_shift_nm',
            'lateral_probe_nm',
            'late_probe_nm',
        )
    )
    box, tips, apertures = _serial_landmarks(model)
    domain = model.domain
    if not isinstance(domain, Box):
        raise ValueError('The offset-window comparison requires the registered box')
    waypoint = point((x, shift, 0))
    apertures['east'] = waypoint
    chamber = _measure(replace(model, domain=box), apertures)
    hull = _measure(model, tips)
    open_native = _native_locations(model, tips)
    intervals = _offset_intervals(model)
    witnesses = _witnesses(model, intervals)
    lateral_model = replace(model, probe=lateral)
    axis = segment_is_free(lateral_model, witnesses['center'], witnesses['span_1'])
    shifted = all(
        segment_is_free(lateral_model, a, b)
        for a, b in pairwise((witnesses['center'], waypoint, witnesses['span_1']))
    )
    cuts = {}
    for label, radius in (('lateral', lateral), ('late', late)):
        cut = replace(model, probe=radius)
        native = _native_locations(cut, witnesses)
        covered = _covered(cut, intervals)
        cuts[label] = dict(
            probe_nm=str(radius),
            model_sha256=cut.digest,
            dfnd=native,
            covered_planes=covered,
            **_reach_record(native['locations'], covered, span_count=len(intervals)),
        )
    observation = dict(
        model_sha256=model.digest,
        witness_positions_nm={k: list(map(str, p)) for k, p in witnesses.items()},
        intervals_nm=[_values(bounds) for bounds in intervals],
        cuts=cuts,
    )
    return dict(
        open_hull=hull,
        open_chamber=chamber,
        open_native=open_native,
        lateral_axis_free=axis,
        lateral_shifted_path_free=shifted,
        exact_window_plane_covered_at_late=not section_fits(
            replace(model, probe=late), _rectangle(0, x, *domain.upper[1:])
        ),
        native=observation,
        independent=_evaluate_case(model, observation, x),
    )


def nearby_span_reference() -> dict:
    """Resolve the positive-volume question left open by the nearby sleeve bounds."""
    cfg = _config()
    case = _read(PARENT / 'predictions_v1.json.gz', PRIOR_CUTS)['cases']['nearby']
    source = _models()['nearby']
    if case['model_sha256'] != source.digest:
        raise ValueError('The nearby-span reference requires the original geometry')
    cut = replace(source, probe=Fraction(cfg['lateral_probe_nm']))
    intervals = [(Fraction(a), Fraction(b)) for a, b in case['intervals_nm']]
    a, b = ((low + high) / 2 for low, high in intervals[:2])
    span = _mean(cut, a, b)
    return dict(
        probe_nm=str(cut.probe),
        span_nm=span['bounds_nm'],
        sleeve_half_nm=str(H / 2),
        checked=span['volumes'][0],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    stage = parser.add_mutually_exclusive_group()
    stage.add_argument(
        '--case', choices=('serial', 'nearby', 'moved', 'internal', 'wide', 'offset')
    )
    stage.add_argument('--reference', action='store_true')
    stage.add_argument('--nearby-span', action='store_true')
    stage.add_argument('--model', action='store_true')
    args = parser.parse_args()
    if args.model:
        args.output.write_text(
            json.dumps(offset_model().to_record(), indent=1, sort_keys=True) + '\n'
        )
    elif args.reference:
        _write(args.output, offset_reference())
    elif args.nearby_span:
        _write(args.output, nearby_span_reference())
    else:
        _write(args.output, study(args.case))
