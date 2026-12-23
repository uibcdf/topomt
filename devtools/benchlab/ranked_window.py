"""Check the smallest compatible chamber window on a reserved bent arm."""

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
from devtools.benchlab.elbow_evaluation import paths_are_free
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.nonaxial_window_selection import _interval, check_cuts
from devtools.benchlab.relocated_window import _profile, _resize_ring
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.benchlab.window_shape import PROBE
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.dfnd import region_graph

PROTOCOL = 'c96188d7e3fbca2fb3cc3e3c78b2b7a02ab23ffbafd8757a478e22c1d3064b14'
PROTOCOL_PATH = elbow.CASE / 'ranked_window_protocol.md'
WINDOW = F(3, 4)
DISTAL = F(1)


def reserved_arm() -> tuple[Model, dict[str, list[Point]]]:
    """Build the extended bent arm with an additional interior collar."""
    if sha256(PROTOCOL_PATH.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed ranked window protocol')
    grid = dict(elbow.config(), half_grid=[6, 2, 1], probe_radius_nm=PROBE)
    origin = (0, 0, 0)
    legs = {
        'west': [origin, (-6, 0, 0)],
        'north': [origin, (0, 2, 0)],
        'south': [origin, (0, -2, 0)],
        'turned': [origin, (5, 0, 0), (5, 2, 0)],
    }
    holes = lattice.vacant_sites(
        [(a, b) for route in legs.values() for a, b in zip(route, route[1:])]
    )
    source = lattice.lattice_model(grid, holes, PROTOCOL)
    caps = ((0, 0, F(-1, 4)), (0, 0, F(1, 4)))
    source = replace(
        source,
        atoms=tuple(
            replace(atom, radius=F(1, 16)) if atom.center in caps else atom
            for atom in source.atoms
        ),
    )
    for position, radius in (
        (F(1, 4), F(1, 16)),
        (F(1, 2), F(3, 32)),
        (DISTAL, F(19, 128)),
    ):
        source = _resize_ring(source, position, radius)
    paths = {
        name: [point([F(value, 4) for value in node]) for node in route]
        for name, route in legs.items()
    }
    return source, paths


def select_by_area(rows: list[dict]) -> dict:
    """Rank possible windows only when the winning area is separated in bounds."""
    compatible = [row for row in rows if row['status'] != 'excluded']
    areas = {row['position_nm']: _interval(row['area_nm2']) for row in compatible}
    for row in compatible:
        x = row['position_nm']
        if row['status'] == 'supported' and all(
            areas[x][1] < bounds[0] for other, bounds in areas.items() if other != x
        ):
            return dict(status='selected', selected_nm=x, possible_nm=list(areas))
    status = 'ambiguous' if len(compatible) > 1 else 'unresolved'
    return dict(
        status=status if compatible else 'no_supported_boundary',
        selected_nm=None,
        possible_nm=list(areas),
    )


def predict() -> dict:
    """Freeze both rankings before using the reference window."""
    source, paths = reserved_arm()
    tube = window_sides.tube()
    if not isinstance(tube.domain, Box):
        raise ValueError('The negative control requires an axial box')
    start = perf_counter()
    cache: dict = {}
    cases = {
        'extended_arm': _profile(source, paths['turned'][1][0], cache),
        'uniform_tube': _profile(tube, tube.domain.upper[0], cache),
    }
    for profile in cases.values():
        profile['area_rank'] = select_by_area(profile['stations'])
    return dict(
        schema='topomt.benchlab.ranked-window/1',
        protocol_sha256=PROTOCOL,
        cases=cases,
        profile_seconds=perf_counter() - start,
    )


def evaluate(predictions: Path, backends: tuple[str, ...]) -> dict:
    """Score the frozen ranking with checked cut, route and volume evidence."""
    payload = predictions.read_bytes()
    frozen = json.loads(gzip.decompress(payload))
    if frozen['protocol_sha256'] != PROTOCOL:
        raise ValueError('The frozen ranking used a different protocol')
    source, paths = reserved_arm()
    case, tube = (frozen['cases'][name] for name in ('extended_arm', 'uniform_tube'))
    if (
        case['source_sha256'] != source.digest
        or tube['source_sha256'] != window_sides.tube().digest
    ):
        raise ValueError('The frozen ranking used different model geometry')
    if any(row['area_rank'] != select_by_area(row['stations']) for row in (case, tube)):
        raise ValueError('The recorded ranking differs from the declared rule')
    start = perf_counter()
    core = paths['turned'][0]
    routes = paths_are_free(source, paths)
    chord_free = segment_is_free(source, core, paths['turned'][-1])
    if not all(routes.values()) or chord_free:
        raise ArithmeticError(
            'The reserved bent arm fails the independent route checks'
        )
    lo, hi = F(-1, 4), F(1, 4)
    box = Box(point((lo, lo, lo)), point((WINDOW, hi, hi)))
    necks = {
        'east': point((WINDOW, 0, 0)),
        'west': point((lo, 0, 0)),
        'north': point((0, hi, 0)),
        'south': point((0, lo, 0)),
    }
    ranked = case['area_rank']
    cuts = check_cuts(
        source,
        box,
        paths,
        necks,
        {WINDOW, DISTAL, *map(F, ranked['possible_nm'])},
        backends,
    )
    matches = ranked['selected_nm'] == str(WINDOW)
    negative_abstains = tube['area_rank']['selected_nm'] is None
    return dict(
        schema='topomt.benchlab.ranked-window.check/1',
        prediction_sha256=sha256(payload).hexdigest(),
        backends=list(backends),
        routes_free=routes,
        chord_free=chord_free,
        reference_window_nm=str(WINDOW),
        distal_plane_nm=str(DISTAL),
        ranked=ranked,
        negative_abstains=negative_abstains,
        meets_panel_criterion=negative_abstains and matches,
        verification_seconds=perf_counter() - start,
        **cuts,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--verify', type=Path, help='Score a frozen prediction archive')
    parser.add_argument(
        '--rust-library', type=Path, help='Isolated Rust clipper for verification'
    )
    args = parser.parse_args()
    if args.verify is None:
        _write(args.output, predict())
    else:
        extension = _load_extension(args.rust_library) if args.rust_library else None
        backends = ('python', 'rust') if extension is not None else ('python',)
        with (
            patch.object(region_graph, '_load_installed_extension', lambda: extension)
            if extension is not None
            else nullcontext()
        ):
            _write(args.output, evaluate(args.verify, backends))
