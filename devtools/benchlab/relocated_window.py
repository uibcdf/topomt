"""Prospectively test a diameter-scale window rule on a matched bent arm."""

import argparse
import gzip
import json
from contextlib import nullcontext
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

from devtools.benchlab import atomic_junction_reference as lattice
from devtools.benchlab import four_window_elbows as elbow
from devtools.benchlab import window_sides
from devtools.benchlab.chamber_boundary_area import area_bounds
from devtools.benchlab.chamber_boundary_sections import _rectangle
from devtools.benchlab.elbow_evaluation import changed_balls_clear_box, paths_are_free
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.nonaxial_window_profile import _minimum
from devtools.benchlab.nonaxial_window_selection import (
    STEP,
    Interval,
    _interval,
    check_cuts,
    evidence,
    select,
)
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.benchlab.window_shape import PROBE
from devtools.reference_validator.model import Box, Model, point, record_digest
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.dfnd import region_graph

PROTOCOL = 'c1fb5219b6e7151ee3415adfdbedc51d3743ea78b9fcf9f7ddacd246a22b679d'
PROTOCOL_PATH = elbow.CASE / 'relocated_window_protocol.md'
WINDOW = F(1, 2)
DISTAL = F(3, 4)


def _resize_ring(source: Model, x: F, radius: F) -> Model:
    sites = {
        point((x, F(y, 4), F(z, 4))) for y, z in ((-1, 0), (1, 0), (0, -1), (0, 1))
    }
    original = {atom.center for atom in source.atoms if atom.radius == F(1, 8)}
    if not sites.issubset(original):
        raise ValueError('The registered ring requires four original wall atoms')
    return replace(
        source,
        atoms=tuple(
            replace(atom, radius=radius) if atom.center in sites else atom
            for atom in source.atoms
        ),
        source_sha256=record_digest(
            dict(parent=source.digest, plane_nm=str(x), radius_nm=str(radius))
        ),
    )


def geometry() -> tuple[
    dict[str, Model], dict[str, list[Point]], Box, dict[str, Point]
]:
    """Build the paired geometries and their independently declared central box."""
    if sha256(PROTOCOL_PATH.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed relocated window protocol')
    grid = dict(elbow.config(), half_grid=[5, 2, 1], probe_radius_nm=PROBE)
    origin = (0, 0, 0)
    legs = {
        'west': [origin, (-5, 0, 0)],
        'north': [origin, (0, 2, 0)],
        'south': [origin, (0, -2, 0)],
        'turned': [origin, (4, 0, 0), (4, 2, 0)],
    }
    holes = lattice.vacant_sites(
        [(a, b) for route in legs.values() for a, b in zip(route, route[1:])]
    )
    native = lattice.lattice_model(grid, holes, PROTOCOL)
    capped = replace(
        native,
        atoms=tuple(
            replace(atom, radius=F(1, 16))
            if atom.center in ((0, 0, F(-1, 4)), (0, 0, F(1, 4)))
            else atom
            for atom in native.atoms
        ),
    )
    base = _resize_ring(capped, F(1, 4), F(1, 16))
    models = dict(
        moved_window=base,
        moved_window_tight_neck=_resize_ring(base, DISTAL, F(19, 128)),
    )
    paths = {
        name: [point([F(value, 4) for value in node]) for node in route]
        for name, route in legs.items()
    }
    lo, hi = F(-1, 4), F(1, 4)
    box = Box(point((lo, lo, lo)), point((WINDOW, hi, hi)))
    necks = {
        'east': point((WINDOW, 0, 0)),
        'west': point((lo, 0, 0)),
        'north': point((0, hi, 0)),
        'south': point((0, lo, 0)),
    }
    return models, paths, box, necks


def diameter_evidence(
    area: Interval,
    shoulders: list[tuple[Interval, Interval]],
    inward: Interval,
    outward: Interval,
) -> str:
    """Require both short-range minima and a positive diameter-scale contrast."""
    decisions = {
        evidence(area, left, right, inward, outward) for left, right in shoulders
    }
    if 'excluded' in decisions:
        return 'excluded'
    return 'supported' if decisions == {'supported'} else 'unresolved'


def _profile(source: Model, end: F, cache: dict) -> dict:
    diameter = 2 * source.probe
    offsets = (source.probe / 2, source.probe)
    areas: dict[F, Interval] = {}
    statuses: dict[F, list[str]] = {}
    rows = []

    def area(x: F) -> Interval:
        if x not in areas:
            areas[x] = area_bounds(source, _rectangle(0, x, F(1, 8), F(1, 8)))
        return areas[x]

    for step in range(1, int(end / STEP) + 1):
        x = step * STEP
        if x < diameter or x + diameter > end:
            continue
        anchor = point((x, 0, 0))
        inward, outward = [
            window_sides.side(source, 0, direction, diameter, anchor, cache)
            for direction in (-1, 1)
        ]
        a, b = _interval(inward['volume_nm3']), _interval(outward['volume_nm3'])
        section = area(x)
        shoulders = [(area(x - offset), area(x + offset)) for offset in offsets]
        decision = diameter_evidence(section, shoulders, a, b)
        statuses[x] = [decision]
        rows.append(
            dict(
                position_nm=str(x),
                area_nm2=list(map(str, section)),
                shoulder_areas_nm2=[
                    [list(map(str, left)), list(map(str, right))]
                    for left, right in shoulders
                ],
                inward_minus_outward_nm3=list(map(str, (a[0] - b[1], a[1] - b[0]))),
                volume_certificates=[
                    side['volume_certificate_sha256'] for side in (inward, outward)
                ],
                status=decision,
            )
        )
    return dict(
        source_sha256=source.digest,
        stations=rows,
        minimum_area_nm=_minimum(rows, 'area_nm2') if rows else [],
        **select(statuses),
    )


def predict() -> dict:
    """Freeze the panel's decisions before scoring against the window labels."""
    models, paths, _, _ = geometry()
    tube = window_sides.tube()
    if not isinstance(tube.domain, Box):
        raise ValueError('The negative control requires an axial box')
    first_leg_end = paths['turned'][1][0]
    cache: dict = {}
    start = perf_counter()
    results = {
        name: _profile(model, first_leg_end, cache) for name, model in models.items()
    }
    results['uniform_tube'] = _profile(tube, tube.domain.upper[0], cache)
    return dict(
        schema='topomt.benchlab.relocated-window/1',
        protocol_sha256=PROTOCOL,
        cases=results,
        profile_seconds=perf_counter() - start,
    )


def evaluate(predictions: Path, backends: tuple[str, ...]) -> dict:
    """Score the fixed predictions and verify the held-out cuts independently."""
    payload = predictions.read_bytes()
    frozen = json.loads(gzip.decompress(payload))
    if frozen['protocol_sha256'] != PROTOCOL:
        raise ValueError('The frozen prediction used a different protocol')
    models, paths, box, necks = geometry()
    unchanged = changed_balls_clear_box(
        models['moved_window'], models['moved_window_tight_neck'], box
    )
    if not unchanged['certified']:
        raise ArithmeticError('The distal edit can reach the reference chamber')
    start = perf_counter()
    checked = {}
    for name, source in models.items():
        prediction = frozen['cases'][name]
        if prediction['source_sha256'] != source.digest:
            raise ValueError('The frozen prediction used a different paired geometry')
        routes = paths_are_free(source, paths)
        chord_free = segment_is_free(source, paths['turned'][0], paths['turned'][-1])
        if not all(routes.values()) or chord_free:
            raise ArithmeticError(
                'The bent arm fails the independently checked route requirements'
            )
        positions = {WINDOW, DISTAL, *map(F, prediction['possible_nm'])}
        chosen = prediction['selected_nm']
        checked[name] = dict(
            routes_free=routes,
            chord_free=chord_free,
            matches_reference=chosen == str(WINDOW) if chosen is not None else None,
            **check_cuts(source, box, paths, necks, positions, backends),
        )
    tube = frozen['cases']['uniform_tube']
    if tube['source_sha256'] != window_sides.tube().digest:
        raise ValueError('The frozen prediction used a different negative control')
    negative_abstains = tube['selected_nm'] is None
    return dict(
        schema='topomt.benchlab.relocated-window.check/1',
        prediction_sha256=sha256(payload).hexdigest(),
        reference_window_nm=str(WINDOW),
        distal_plane_nm=str(DISTAL),
        same_reference_box=unchanged,
        backends=list(backends),
        negative_abstains=negative_abstains,
        meets_panel_criterion=negative_abstains
        and all(row['matches_reference'] is True for row in checked.values()),
        cases=checked,
        verification_seconds=perf_counter() - start,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--verify', type=Path, help='Score a frozen prediction archive')
    parser.add_argument(
        '--rust-library', type=Path, help='Isolated Rust clipper for the verification'
    )
    args = parser.parse_args()
    if args.verify is None:
        _write(args.output, predict())
    else:
        extension = _load_extension(args.rust_library) if args.rust_library else None
        with (
            patch.object(region_graph, '_load_installed_extension', lambda: extension)
            if extension is not None
            else nullcontext()
        ):
            backends = ('python', 'rust') if extension is not None else ('python',)
            _write(args.output, evaluate(args.verify, backends))
