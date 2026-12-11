"""Check registered chamber planes independently and compare frozen sections."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.chamber_boundary_sections import (
    DIRECTIONS,
    INPUT,
    PROTOCOL,
    config,
    serial_model,
)
from devtools.benchlab.elbow_evaluation import _four_distinct
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.neck_control_predictions import model as neck_model
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.probe_access_volumes import native_result
from devtools.benchlab.probe_radius_tree import _opening_id
from devtools.benchlab.two_offset_window_evaluation import _landmarks
from devtools.benchlab.two_offset_windows import model as offset_model
from devtools.benchlab.whole_region_limit import _case_limit
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.api import _topography_from_dfnd_result


def _serial_landmarks(source: Model) -> tuple[Box, dict, dict]:
    cfg = config()
    h = Fraction(cfg['spacing_nm'])
    target = Box(
        *(
            point([h * v for v in p])
            for p in cfg['expected_chamber_bounds_in_lattice_units']
        )
    )
    _, tips, apertures = landmarks('long_arm', source)
    for name, (axis, sign) in DIRECTIONS.items():
        boundary = target.upper if sign == 1 else target.lower
        xyz = [Fraction()] * 3
        xyz[axis] = boundary[axis]
        apertures[name] = point(xyz)
    return target, tips, apertures


def _plane_comparison(box: Box, arms: dict) -> dict:
    report = {}
    for name, (axis, sign) in DIRECTIONS.items():
        row = arms[name]
        expected = box.upper[axis] if sign == 1 else -box.lower[axis]
        proximal = row.get('proximal_nm')
        candidates = row.get('global_candidates_nm', [])
        global_minimum = candidates[0] if len(candidates) == 1 else None
        report[name] = dict(
            reference_nm=str(expected),
            proximal_error_nm=str(Fraction(proximal) - expected)
            if proximal is not None
            else None,
            global_error_nm=str(Fraction(global_minimum) - expected)
            if global_minimum is not None
            else None,
            reference_in_global_candidates=expected in map(Fraction, candidates),
        )
    return report


def _native(source: Model, tips: dict) -> dict:
    network, result = native_result(source, backend='python')
    topo = _topography_from_dfnd_result(None, network, result)
    data = getattr(topo, 'dfnd')
    graph = data.dfn.region_graph
    if graph is None:
        raise ValueError('The study requires the original strict region graph')
    locations = {
        name: locate_anchor(data, puw.quantity(list(xyz), 'nm'), backend='python')
        for name, xyz in tips.items()
    }
    center_id = locations['center']['component_id']
    (component,) = [c for c in graph['components'] if c['id'] == center_id]
    families = dict(_check_public(topo, graph))
    return dict(
        result_key=data.dfn.parameters['result_key'],
        component_id=center_id,
        region_count=len(component['region_ids']),
        openings=[len(c['opening_ids']) for c in graph['components']],
        center_reaches_all_mouths=all(
            loc['fit'] == 'free' and loc['component_id'] == center_id
            for loc in locations.values()
        )
        and len({_opening_id(locations[name]) for name in DIRECTIONS} - {None})
        == len(DIRECTIONS)
        and len(component['opening_ids']) == len(DIRECTIONS),
        public_families=families,
    )


def _covered_grid_plane(source: Model, x: Fraction, h: Fraction) -> bool:
    """Cover the distal plane with rational tiles inside specified expanded balls."""
    hull = source.domain
    if not isinstance(hull, Box):
        raise ValueError('The distal construction requires a box hull')
    planes = [(lo, hi) for lo, hi in zip(hull.lower[1:], hull.upper[1:], strict=True)]
    grid = [range(int(lo / h), int(hi / h) + 1) for lo, hi in planes]
    radii = {a.center: a.radius + source.probe for a in source.atoms}
    for iy, iz in product(*grid):
        ys, zs = [
            (max(lo, h * i - h / 2), min(hi, h * i + h / 2))
            for i, (lo, hi) in zip((iy, iz), planes, strict=True)
        ]
        if (iy, iz) == (0, 0):
            continue
        center = point((x, h * iy, h * iz))
        r = radii[center]
        if any(_squared(point((x, y, z)), center) > r**2 for y, z in product(ys, zs)):
            return False
    # Fan the missing tile from its center. Each triangle's outer edge faces
    # one of the enlarged neighbors. Convexity extends vertex coverage to the tile.
    center = point((x, 0, 0))
    for axis, sign in ((1, -1), (1, 1), (2, -1), (2, 1)):
        owner = list(center)
        owner[axis] = sign * h
        owner_point = point(owner)
        ends = []
        for transverse_sign in (-1, 1):
            corner = list(center)
            corner[axis] = sign * h / 2
            corner[3 - axis] = transverse_sign * h / 2
            ends.append(point(corner))
        if any(
            _squared(v, owner_point) > radii[owner_point] ** 2 for v in (center, *ends)
        ):
            return False
    return True


def _serial_reference(source: Model, box: Box, tips: dict, apertures: dict) -> dict:
    cfg = config()
    h = Fraction(cfg['spacing_nm'])
    distal_x = h * cfg['expected_distal_east_plane_in_lattice_units']
    distal = point((distal_x, 0, 0))
    # Probe lies strictly between the two designed axial contact radii.
    between = replace(source, probe=Fraction(15, 128))
    distal_open = segment_is_free(source, distal, tips['east'])
    distal_closed = _covered_grid_plane(between, distal_x, h)
    reaches_proximal = segment_is_free(between, tips['center'], apertures['east'])
    paths = {
        name: segment_is_free(source, tips['center'], tips[name]) for name in DIRECTIONS
    }
    budget = VolumeRequest(absolute_nm3=Fraction(1, 10**9))
    central = _measure(replace(source, domain=box), apertures, budget)
    native = _native(source, tips)
    qualified = (
        all(paths.values())
        and _four_distinct(central)
        and distal_open
        and distal_closed
        and reaches_proximal
    )
    if not qualified or not native['center_reaches_all_mouths']:
        raise ValueError(
            'The reserved reference or native mouth correspondence is unresolved'
        )
    hull = _measure(source, tips, budget)
    if sorted(native['openings']) != sorted(map(len, hull['incidence'].values())):
        raise ValueError('The strict graph and the independently checked hull differ')
    prediction = dict(
        cuts=[dict(result_key=native['result_key'])],
        open_component_id=native['component_id'],
    )
    regions = _case_limit(
        source,
        prediction,
        dict(hull=hull, central=central),
        {},
        methods=(),
        bound_crossing=True,
    )
    return dict(
        center_to_mouth_paths=paths,
        central=central,
        hull=hull,
        distal_plane_nm=str(distal_x),
        intermediate_probe_nm=str(between.probe),
        proximal_reachable_at_intermediate_probe=reaches_proximal,
        complete_distal_plane_covered_at_intermediate_probe=distal_closed,
        dfnd=native,
        whole_region_limit=regions,
    )


def evaluate(predictions_path: Path) -> dict:
    """Receive the frozen predictions and check the constructed reference."""
    raw = predictions_path.read_bytes()
    frozen = json.loads(gzip.decompress(raw))
    if (frozen['input_sha256'], frozen['protocol_sha256']) != (INPUT, PROTOCOL):
        raise ValueError('The scan did not use the registered input and protocol')
    source = serial_model()
    if Fraction(frozen['probe_nm']) != source.probe:
        raise ValueError('The scan and the held-out reference use different probes')
    probe = float(source.probe)
    offset = offset_model(probe)
    box, tips, apertures = _serial_landmarks(source)
    targets = {
        name: (model, landmarks(name, model)[0])
        for name in ('long_arm', 'moved_neck')
        for model in (neck_model(name, probe),)
    }
    targets.update(
        two_offset_windows=(offset, _landmarks(offset)[0]), serial_necks=(source, box)
    )
    comparisons = {}
    for name, (model, target) in targets.items():
        row = frozen['cases'][name]
        if model.digest != row['model_sha256']:
            raise ValueError('The measured and reference models differ')
        comparisons[name] = _plane_comparison(target, row['arms'])
    return dict(
        schema='topomt.benchlab.chamber-boundary.reference/1',
        predictions_sha256=sha256(raw).hexdigest(),
        comparison=comparisons,
        held_out=_serial_reference(source, box, tips, apertures),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('predictions', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, evaluate(args.predictions))
