"""Qualify automatic mouth frames against known bent and straight controls."""

import argparse
from contextlib import nullcontext
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from math import acos, degrees, hypot
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

from devtools.benchlab.atomic_junction_reference import LAB
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.curved_depressions import (
    COURSE,
    PROBES,
    _distance2,
    fixture,
)
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_exit_reference import GROOVE, model_for
from devtools.benchlab.local_exit_study import _opening_at
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.mouth_frame import infer_frame
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.well_collar import build_network
from devtools.benchlab.well_collar import fixture as compact_fixture
from devtools.reference_validator.model import point
from devtools.reference_validator.verify._interval import _sqrt
from topomt.dfnd import DFNDQuery, region_graph
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd.api import _topography_from_dfnd_result

CASE = LAB / 'curved_groove'
PROTOCOL = '179c949f771ed14f3131dbf16863f84572555a1a32f536707cb0ea914a49556d'


def _capture(network, model, backend):
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=float(model.probe),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        min_size=0,
        backend=backend,
        workers=1,
    )
    topo = _topography_from_dfnd_result(None, network, raw)
    data = topo.dfnd
    _check_model(data, model)
    graph = data.dfn.region_graph
    if _check_public(topo, graph) != {'pocket': 1, 'mouth': 1}:
        raise ArithmeticError('The selected reference control has unexpected families')
    pocket = next(f for f in topo.values() if f.feature_type == 'pocket')
    profile = topo.get_feature_depth_profile(pocket.feature_id)
    ((opening_id, entry),) = profile['openings'].items()
    frame = infer_frame(model, graph, opening_id)
    atlas = region_graph._probe_atlas(network, float(model.probe), backend)
    locate = _AnchorLookup(data, graph, atlas)
    for section in frame.get('sections', []):
        if section['status'] != 'accepted':
            continue
        roof = locate.locate(point(list(map(F, section['roof_nm']))))
        inside = locate.locate(point(list(map(F, section['inside_nm']))))
        if (
            _opening_at(roof) != opening_id
            or roof['component_id'] != profile['component_id']
            or inside['hull'] != 'interior'
            or inside['access'] != 'open'
            or inside['component_id'] != profile['component_id']
        ):
            raise ArithmeticError(
                'The inferred section lacks its original parent or mouth'
            )
        section.update(
            roof_patches=roof['patch_ids'], center_regions=inside['region_ids']
        )
    return dict(
        frame=frame,
        parent=pocket.feature_id,
        mouth=entry['mouth_id'],
        **_state(topo, raw),
    )


def _compare(frame, course):
    def angle_from_curve(normal, dx, dy):
        nx, ny, _ = map(F, normal)
        cosine = abs(float(dx * ny - dy * nx)) / hypot(dx, dy)
        return degrees(acos(min(1.0, cosine)))

    segments = list(pairwise(course))
    comparisons = []
    for section in frame['sections']:
        loc = list(map(F, section['roof_nm']))[:2]
        d2, i = min((_distance2(loc, a, b), i) for i, (a, b) in enumerate(segments))
        a, b = segments[i]
        dx, dy = (v - u for u, v in zip(a, b, strict=True))
        angle = angle_from_curve(section['normal'], dx, dy)
        discrepancy = _sqrt(d2, 64)
        comparisons.append(
            dict(
                nearest_segment=i + 1,
                axis_offset_nm=[str(discrepancy.lower), str(discrepancy.upper)],
                transverse_error_deg=angle,
                original_secant_error_deg=angle_from_curve(
                    section['wide_window_normal'], dx, dy
                ),
                within_trial_angle=angle <= 20,
            )
        )
    return comparisons


def study(backends: tuple[str, ...]) -> dict:
    """Replay both strict backends and compare the inferred sections afterwards."""
    if (
        sha256((CASE / 'inferred_frame_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Changed blind frame study protocol')
    models = {
        'shallow': (fixture('shallow'), PROBES),
        'deep': (fixture('deep'), PROBES),
        'straight': (model_for(GROOVE, 1.4), (PROBES[0],)),
        'compact': (compact_fixture('uniform'), (F(3, 32),)),
    }
    results: dict[str, dict] = {}
    for name, (source, probes) in models.items():
        start = perf_counter()
        cuts = {}
        network = build_network(source)
        for probe in probes:
            model = replace(source, probe=probe)
            observed = [_capture(network, model, backend) for backend in backends]
            if any(row != observed[0] for row in observed[1:]):
                raise ArithmeticError(
                    f'The strict backends differ on frame inference in {name}'
                )
            result = observed[0]
            frame = result['frame']
            if name == 'compact':
                if frame['status'] != 'no_longitudinal_route':
                    raise ArithmeticError(
                        'A compact well received a longitudinal frame'
                    )
            else:
                if frame['status'] != 'inferred':
                    raise ArithmeticError(f'{name} did not supply a longitudinal frame')
                benchmark = (
                    COURSE
                    if name in ('shallow', 'deep')
                    else ((F(-8, 10), F(0)), (F(8, 10), F(0)))
                )
                result['comparison'] = _compare(frame, benchmark)
            cuts[str(probe)] = dict(model_sha256=model.digest, **result)
        results[name] = dict(cuts=cuts, seconds=perf_counter() - start)
    for probe in PROBES:
        a, b = [
            results[case]['cuts'][str(probe)]['frame'] for case in ('shallow', 'deep')
        ]
        if a['path_nm'] != b['path_nm'] or any(
            x['roof_nm'] != y['roof_nm'] or x['normal'] != y['normal']
            for x, y in zip(a['sections'], b['sections'], strict=True)
        ):
            raise ArithmeticError('Matched apertures gave incompatible inferred frames')
    return dict(
        schema='topomt.benchlab.inferred-mouth-frame/1',
        protocol_sha256=PROTOCOL,
        backends=list(backends),
        models=results,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    extension = _load_extension(args.rust_library) if args.rust_library else None
    backends = ('python', 'rust') if extension else ('python',)
    with (
        patch.object(region_graph, '_load_installed_extension', lambda: extension)
        if extension
        else nullcontext()
    ):
        _write(args.output, study(backends))
