"""Compare local widths and entry depths along two matched bent depressions."""

import argparse
from contextlib import nullcontext
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path
from time import perf_counter
from typing import Literal
from unittest.mock import patch

import topomt as tpm
from devtools.benchlab.atomic_junction_reference import LAB
from devtools.benchlab.catalog_reference import uniform_pdb_model
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.lateral_barrier import _blockers
from devtools.benchlab.local_exit_study import _opening_at
from devtools.benchlab.open_depression_depth import DOWN, _event
from devtools.benchlab.partly_covered_groove import (
    _face_margin,
    _grids,
    _local_capacity,
    _opening_measure,
    _rectangular_roof,
)
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.rust_clipping import _load_extension
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _sqrt
from topomt import pyunitwizard as puw
from topomt.dfnd import region_graph
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd.identity import _digest

PITCH = F(3, 8)
CARVE = F(5, 4) * PITCH
BUFFER = PITCH / 4
AXES = (range(-5, 6), range(-4, 7), range(6))
COURSE = tuple(tuple(PITCH * q for q in p) for p in ((-3, -2), (0, -2), (3, 2), (3, 4)))
PROBES = (F(0.14), F(0.16))
RADIUS = F(0.188)
PROTOCOL = 'b6554230bb2777f3af065d9ee3f28c7e610773c077b0c621e4a8be36fb067a04'
INPUTS = {
    'shallow': (
        'curved_groove',
        4,
        '03875d5473d60c1b9bb8459675ec329227044b8cce505430f54380ebdb909507',
    ),
    'deep': (
        'deep_bent_depression',
        1,
        'dfb45dfe4a7a3b6d42a2a583ae0bce25f2803c8941554c06c49b2646e0b92af2',
    ),
}
Backend = Literal['python', 'rust']


def _distance2(p, a, b):
    delta = tuple(y - x for x, y in zip(a, b, strict=True))
    offset = tuple(y - x for x, y in zip(a, p, strict=True))
    along = sum(u * v for u, v in zip(offset, delta, strict=True))
    t = max(F(0), min(F(1), along / sum(u * u for u in delta)))
    return sum((u - t * v) ** 2 for u, v in zip(offset, delta, strict=True))


def fixture(case: str) -> Model:
    """Verify source order, matched box and both cuts of the same planar course."""
    folder, start_layer, digest = INPUTS[case]
    model = uniform_pdb_model(LAB / folder / 'input.pdb', digest, RADIUS, PROBES[0])
    removed = {
        (i, j)
        for i, j in product(*AXES[:2])
        if min(_distance2((i * PITCH, j * PITCH), a, b) for a, b in pairwise(COURSE))
        < CARVE**2
    }
    expected = tuple(
        point((i * PITCH, j * PITCH, k * PITCH))
        for i, j, k in product(*AXES)
        if k < start_layer or (i, j) not in removed
    )
    if tuple(a.center for a in model.atoms) != expected or not set(
        model.domain.vertices
    ) <= set(expected):
        raise ValueError(
            'The received argon lattice differs from the matched construction'
        )
    return model


def _normal(a, b):
    x, y = (v - u for u, v in zip(a, b, strict=True))
    length = _sqrt(x**2 + y**2, 64)
    if length.lower != length.upper or length.lower <= 0:
        raise ValueError(
            'The supplied course requires a nonzero rational segment length'
        )
    return point((-y / length.lower, x / length.lower, 0))


def _fit_and_escape(model, station, top):
    x, y, start = station
    distances = [
        (
            (x - a.center[0]) ** 2 + (y - a.center[1]) ** 2,
            a.center[2],
        )
        for a in model.atoms
    ]
    at_station = min(d2 + (start - z) ** 2 for d2, z in distances)
    along_ray = min(d2 + max(start - z, F(0), z - top) ** 2 for d2, z in distances)
    if at_station != along_ray:
        raise ArithmeticError(
            'The extended path loses clearance away from its starting station'
        )
    distance = _sqrt(at_station, 96)
    return [str(distance.lower - RADIUS), str(distance.upper - RADIUS)]


def _section(model, a, b, start):
    x, y = ((u + v) / 2 for u, v in zip(a, b, strict=True))
    normal = _normal(a, b)
    at_layer4 = point((x, y, 4 * PITCH))
    roof = point((x, y, 5 * PITCH))
    low = point((x, y, start))
    depth = _event(model, roof, DOWN)
    walls = [
        _event(model, at_layer4, direction)
        for direction in (point([-n for n in normal]), normal)
    ]
    if any(row['kind'] != 'wall' for row in (depth, *walls)):
        raise ArithmeticError(
            'A registered cross-section lacks the floor or opposing walls'
        )
    widths = [
        sum(map(F, values))
        for values in zip(*(wall['distance_nm'] for wall in walls), strict=True)
    ]
    d0, d1 = map(F, depth['distance_nm'])
    return dict(
        normal=list(map(str, normal)),
        roof_nm=list(map(str, roof)),
        common_depth_point_nm=list(map(str, at_layer4)),
        lowest_tested_point_nm=list(map(str, low)),
        shared_fit_escape_limit_nm=_fit_and_escape(model, low, roof[2]),
        depth_nm=depth['distance_nm'],
        floor_atoms=depth['atoms'],
        width_nm=list(map(str, widths)),
        opposing_walls=walls,
        depth_over_width=list(map(str, (d0 / widths[1], d1 / widths[0]))),
    )


def reference(model: Model, case: str, probe: F) -> dict:
    """Certify the whole directed escape strip and measure three local sections."""
    if not isinstance(model.domain, Box):
        raise ValueError('The reference requires the original lattice box')
    model = replace(model, probe=probe)
    x, y, z = _grids(model)
    xbounds, ybounds, zbounds = [(g[0], g[-1]) for g in (x, y, z)]
    margin = min(
        _face_margin(model, (y, z), 0, xbounds[0], (ybounds, zbounds)),
        _face_margin(model, (y, z), 0, xbounds[1], (ybounds, zbounds)),
        _face_margin(model, (x, z), 1, ybounds[0], (xbounds, zbounds)),
        _face_margin(model, (x, z), 1, ybounds[1], (xbounds, zbounds)),
        _face_margin(model, (x, y), 2, zbounds[0], (xbounds, ybounds)),
    )
    start = INPUTS[case][1] * PITCH
    uncarved_d2 = min(
        min(_distance2(atom.center[:2], a, b) for a, b in pairwise(COURSE))
        for atom in model.atoms
        if atom.center[2] >= start
    )
    # The course plus the planar buffer clears retained sites in carved layers.
    # Lower layers are at least one full pitch below every possible starting center.
    if (
        uncarved_d2 < CARVE**2
        or any(
            not bounds[0] <= q - BUFFER <= q + BUFFER <= bounds[1]
            for station in COURSE
            for q, bounds in zip(station, (xbounds, ybounds), strict=True)
        )
        or min(PITCH, CARVE - BUFFER) <= RADIUS + probe
        or margin <= 0
    ):
        raise ArithmeticError(
            'The continuous escape strip or the other hull walls fail'
        )
    first, last = (point((*xy, 4 * PITCH)) for xy in (COURSE[0], COURSE[-1]))
    blockers = _blockers(model, first, last)
    if not blockers:
        raise ArithmeticError('The straight endpoint chord has lost its obstruction')
    return dict(
        minimum_upward_start_nm=str(start),
        planar_buffer_nm=str(BUFFER),
        open_strip_clearance_margin_nm=str(
            min(PITCH, CARVE - BUFFER) - (RADIUS + probe)
        ),
        other_hull_faces_cover_margin_nm2=str(margin),
        chord_blockers=blockers,
        sections=[_section(model, a, b, start) for a, b in pairwise(COURSE)],
    )


def _locate_sections(data, graph, model, backend, regions):
    atlas = region_graph._probe_atlas(data.network, float(model.probe), backend)
    lookup = _AnchorLookup(data, graph, atlas)
    owners = []
    for region in regions:
        roof, common, lowest = (
            lookup.locate(point(list(map(F, region[name]))))
            for name in ('roof_nm', 'common_depth_point_nm', 'lowest_tested_point_nm')
        )
        oid = _opening_at(roof)
        if any(
            row['hull'] != 'interior'
            or row['access'] != 'open'
            or row['component_id'] != roof['component_id']
            or oid not in {o['id'] for o in row['openings']}
            for row in (common, lowest)
        ):
            raise ArithmeticError(
                f'DFND disagrees with a verified exit near {region["roof_nm"]}'
            )
        owners.append(
            dict(
                component=roof['component_id'],
                opening=oid,
                roof_patches=roof['patch_ids'],
                common_regions=common['region_ids'],
                low_regions=lowest['region_ids'],
            )
        )
    return owners


def _capture(case, model, proof, roof, backend):
    folder = INPUTS[case][0]
    topo = tpm.get_topography(
        str(LAB / folder / 'input.pdb'),
        method='dfnd',
        probe_radius=puw.quantity(float(model.probe), 'nm'),
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
        min_size=0,
        workers=1,
        backend=backend,
    )
    data = topo.dfnd
    _check_model(data, model)
    graph = data.dfn.region_graph
    families = _check_public(topo, graph)
    if families != {'pocket': 1, 'mouth': 1}:
        raise ArithmeticError(f'Unexpected strict families in {case}: {families}')
    parent = next(f for f in topo.values() if f.feature_type == 'pocket')
    mouth = topo.get_feature_depth_profile(parent.feature_id)
    owners = _locate_sections(data, graph, model, backend, proof['sections'])
    if any(
        row['component'] != mouth['component_id']
        or row['opening'] not in mouth['openings']
        for row in owners
    ):
        raise ArithmeticError('The distributed exits lack their original public parent')
    (opening,) = mouth['openings'].values()
    return dict(
        parent=parent.feature_id,
        mouth=opening['mouth_id'],
        owners=owners,
        areas_nm2=_opening_measure(model, graph, roof),
        wet_key=_digest(
            'wet',
            {
                k: graph[k]
                for k in ('nodes', 'components', 'openings', 'patches', 'seams')
            },
        ),
        dry_key=_digest('dry', [row.raw_record for row in data.dfn.components.dry]),
        result_key=data.dfn.parameters['result_key'],
    )


def study(backends: tuple[Backend, ...]) -> dict:
    """Qualify the matched roof and compare sampled opposing walls and entry depth."""
    protocol_path = LAB / INPUTS['shallow'][0] / 'protocol.md'
    if sha256(protocol_path.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed bend comparison protocol')
    models = {case: fixture(case) for case in INPUTS}
    roof_sites = [
        {a.center for a in model.atoms if a.center[2] == 5 * PITCH}
        for model in models.values()
    ]
    if roof_sites[0] != roof_sites[1] or max(PROBES) + RADIUS >= PITCH:
        raise ValueError('The two upper hulls require identical free area')
    cuts = []
    for radius in PROBES:
        start = perf_counter()
        roof = _rectangular_roof(replace(models['shallow'], probe=radius))
        observations = {}
        for case, source in models.items():
            model = replace(source, probe=radius)
            proof = reference(model, case, radius)
            records = [
                _capture(case, model, proof, roof, backend) for backend in backends
            ]
            if any(other != records[0] for other in records[1:]):
                raise ArithmeticError('Strict backends differ on the matched bend')
            observations[case] = dict(
                model_sha256=model.digest,
                reference=proof,
                local_capacity=_local_capacity(
                    LAB / INPUTS[case][0] / 'input.pdb', radius
                ),
                **records[0],
            )
        cuts.append(
            dict(
                probe_nm=str(radius),
                seconds=perf_counter() - start,
                models=observations,
            )
        )
    return dict(
        schema='topomt.benchlab.curved-depressions/1',
        backends=list(backends),
        protocol_sha256=PROTOCOL,
        inputs={case: model.source_sha256 for case, model in models.items()},
        cuts=cuts,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    extension = _load_extension(args.rust_library) if args.rust_library else None
    selected: tuple[Backend, ...] = ('python', 'rust') if extension else ('python',)
    with (
        patch.object(region_graph, '_load_installed_extension', lambda: extension)
        if extension
        else nullcontext()
    ):
        _write(args.output, study(selected))
