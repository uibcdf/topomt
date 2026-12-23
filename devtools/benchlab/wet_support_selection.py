"""Select local courses, measure their paired walls and certify persistent enclosure."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from functools import reduce
from hashlib import sha256
from itertools import combinations, pairwise
from pathlib import Path

from devtools.benchlab import curved_depressions as bends
from devtools.benchlab import well_collar as wells
from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.bent_course_recovery import _fractions, _receive
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.catalog_topology import PDBS, STUDIES, read_reference
from devtools.benchlab.folded_mouth_frames import _checked_patch_points, _face_inventory
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.interior_groove_course import paired_spans
from devtools.benchlab.mouth_frame import _rectangular_face
from devtools.benchlab.shallow_section_routes import _section
from devtools.benchlab.wall_extent import _intersect, _union
from devtools.benchlab.wall_rays import along, hull_distance
from devtools.benchlab.wet_route_and_lineage import _restore, _route_view
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import (
    cell_is_free,
    contains,
    segment_is_free,
)
from topomt import pyunitwizard as puw
from topomt.dfnd._channel_geometry import squared
from topomt.dfnd.core.probe_regions import ProbeAtlas, cross, dot, sub

Point = tuple[F, F, F]
Span = tuple[F, F]
REACHES = (2, 4)


def interior_inset(model: Model, path: list[Point]) -> tuple[list[Point], F, F]:
    """Taper a free surface course toward the hull centroid with a strict swept bound."""
    if len(path) < 2 or not all(
        segment_is_free(model, a, b) for a, b in pairwise(path)
    ):
        raise ValueError('Expected a strictly clear course with at least one edge')
    margin = min(
        _sqrt(squared(atom.center, _closest(atom.center, a, b)), 64).lower
        - atom.radius
        - model.probe
        for a, b in pairwise(path)
        for atom in model.atoms
    )
    vertices = model.domain.vertices
    center = point([sum(v) / len(v) for v in zip(*vertices, strict=True)])
    distance = max(_sqrt(squared(p, center), 64).upper for p in path)
    if margin <= 0 or distance <= 0:
        raise ValueError('No positive inset bound at the requested precision')
    # Round the dimensionless interpolation inward to keep the replay compact.
    fraction = min(F(1, 4), F((margin * 2**24) // (2 * distance), 2**24))
    if fraction <= 0:
        raise ValueError('The inset bound is below the minimum interpolation step')
    return (
        [point(along(p, sub(center, p), fraction)) for p in path],
        fraction,
        margin - fraction * distance,
    )


def paired_run_bounds(edges: list[tuple[F, list[Span]]]) -> Span:
    """Measure total and longest continuous length along ordered normalized edges."""
    total = longest = carry = F(0)
    for length, spans in edges:
        tail = F(0)
        for a, b in spans:
            local = length * (b - a)
            run = local + (carry if a == 0 else F(0))
            total += local
            longest = max(longest, run)
            if b == 1:
                tail = run
        carry = tail
    return total, longest


def _paired_wall_profile(
    model: Model, path: list[Point], normals: list[tuple[Point, ...]], scale: int
) -> dict:
    lower, upper = [], []
    raw = []
    for (a, b), carriers in zip(pairwise(path), normals, strict=True):
        axis = sub(b, a)
        size = _sqrt(dot(axis, axis), 64)
        tested = [_paired_direction(model, a, b, n, scale) for n in carriers]
        lo = reduce(_intersect, (bounds for bounds, _, _ in tested)) if tested else []
        hi = (
            _union(h for _, spans, _ in tested for h in spans)
            if tested
            else [(F(0), F(1))]
        )
        lower.append((size.lower, lo))
        upper.append((size.upper, hi))
        raw.append(
            dict(
                status='bounded' if tested else 'no_carrier',
                directions=[details for _, _, details in tested],
                paired_parameters_lower=[[str(u), str(v)] for u, v in lo],
                paired_parameters_upper=[[str(u), str(v)] for u, v in hi],
            )
        )
    total_lo, longest_lo = paired_run_bounds(lower)
    total_hi, longest_hi = paired_run_bounds(upper)
    return dict(
        reach_in_probe_radii=scale,
        course_length_nm=[
            str(sum(length for length, _ in rows)) for rows in (lower, upper)
        ],
        total_paired_nm=[str(total_lo), str(total_hi)],
        longest_paired_nm=[str(longest_lo), str(longest_hi)],
        edges=raw,
    )


def _paired_direction(
    model: Model, a: Point, b: Point, normal: Point, scale: int
) -> tuple[list[Span], list[Span], dict]:
    transverse = point(cross(normal, sub(b, a)))
    if not any(transverse):
        return [], [(F(0), F(1))], dict(status='no_transverse')
    norm = _sqrt(dot(transverse, transverse), 64).upper
    ray = point([x / norm for x in transverse])
    opposite = point([-x for x in ray])
    available = min(
        hull_distance(model, end, side) for end in (a, b) for side in (ray, opposite)
    )
    requested = model.probe * scale
    hit = min(requested, available)
    displacement = point([hit * x for x in ray])
    lo, hi = paired_spans(model, a, b, displacement) if hit else ([], [])
    return (
        lo,
        hi,
        dict(
            status='bounded',
            hull_limited=hit < requested,
            ray_nm=list(map(str, displacement)),
            paired_parameters_lower=[[str(u), str(v)] for u, v in lo],
            paired_parameters_upper=[[str(u), str(v)] for u, v in hi],
        ),
    )


def _atlas(model: Model) -> ProbeAtlas:
    return ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )


def _record_route(topo, parent: str, path: list[Point]) -> dict:
    report = _route_view(topo, parent, path)
    return dict(
        status='measured',
        path_nm=[list(map(str, p)) for p in path],
        source_atoms=sorted(
            {i for w in report['limiting_positions'] for i in w['atom_indices']}
        ),
    )


def _planar(name: str, model: Model, *, score_bend: bool) -> dict:
    topo, _, graph, component, _ = _receive(wells.build_network(model), model)
    (oid,) = component['opening_ids']
    ids = graph['openings'][oid - 1]['patch_ids']
    frame = _rectangular_face(model, graph, ids)
    if frame is None:
        raise ValueError('The planar control has lost its Cartesian carrier')
    corners, _, inward = frame
    atlas = _atlas(model)
    (parent,) = [p.feature_id for p in topo.values() if p.feature_type == 'pocket']
    mouth = topo.get_feature_depth_profile(parent)['openings'][oid]['mouth_id']
    layers = []
    for depth in (F(1, 2), F(2)):
        path, pieces, vertices = _section(atlas, corners, inward, model.probe * depth)
        row = dict(
            depth_in_probe_radii=str(depth), section_pieces=pieces, vertices=vertices
        )
        if path:
            row.update(
                **_record_route(topo, parent, path),
                reaches=[
                    _paired_wall_profile(
                        model, path, [(inward,)] * (len(path) - 1), scale
                    )
                    for scale in REACHES
                ],
            )
            if score_bend:
                row['construction_coverage'] = _fractions(path, model.probe)['1']
        else:
            row['status'] = 'unresolved'
        layers.append(row)
    return dict(
        system=name,
        model_sha256=model.digest,
        probe_nm=str(model.probe),
        result_key=topo.dfnd.dfn.parameters['result_key'],
        parent=parent,
        mouth=mouth,
        layers=layers,
    )


def _corner(reference: dict, profile: dict, archive: dict) -> dict:
    model = catalog_hull_model(PDBS['edge_cavity'], reference, profile)
    if model.digest != archive['model_sha256']:
        raise ArithmeticError('The frozen surface route describes a different input')
    topo, _, graph, component, _ = _receive(wells.build_network(model), model)
    (oid,) = component['opening_ids']
    patches = [graph['patches'][i] for i in graph['openings'][oid - 1]['patch_ids']]
    inventory, by_plane = _face_inventory(model, patches)
    (parent,) = [f.feature_id for f in topo.values() if f.feature_type == 'pocket']
    if len(by_plane) == 1:
        atlas = _atlas(model)
        chords = [
            (a, b)
            for patch in patches
            for a, b in combinations(
                sorted(_checked_patch_points(model, atlas, patch, [])), 2
            )
            if segment_is_free(model, a, b)
        ]
        surface = list(max(chords, key=lambda ends: squared(*ends)))
    else:
        surface = [point(list(map(F, p))) for p in archive['surface_route']['path_nm']]
    path, fraction, margin = interior_inset(model, surface)
    normals = []
    for a, b in pairwise(surface):
        local = [
            point(plane[:3])
            for plane in by_plane
            if dot(plane[:3], a) == dot(plane[:3], b) == plane[3]
        ]
        normals.append(tuple(local))
    captured = _record_route(topo, parent, path)
    key = topo.dfnd.dfn.parameters['result_key']
    mouth = topo.get_feature_depth_profile(parent)['openings'][oid]['mouth_id']
    restored = _restore(topo)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        if _route_view(topo, parent, path) != _route_view(restored, parent, path):
            raise ArithmeticError('The corner route lost its clearance readback')
        if any(
            topo.get_feature_spatial_support(k)
            != restored.get_feature_spatial_support(k)
            for k in (parent, mouth)
        ):
            raise ArithmeticError('The corner route lost its registered support')
    return dict(
        result_key=key,
        model_sha256=model.digest,
        probe_nm=str(model.probe),
        parent=parent,
        mouth=mouth,
        charted_planes=len(by_plane),
        carrier_patches=len(inventory),
        inset_fraction=str(fraction),
        swept_clearance_nm=str(margin),
        reaches=[
            _paired_wall_profile(model, path, normals, scale) for scale in REACHES
        ],
        readback_preserved=True,
        **captured,
    )


def _enclosed_box(model: Model, xyz: Point, start: F, stop: F, base_upper: F) -> dict:
    """Certify a fixed axis-aligned box for every probe radius in the interval."""
    limit = replace(model, probe=stop)

    def box_at(half: F) -> Box:
        return Box(point([x - half for x in xyz]), point([x + half for x in xyz]))

    lo, hi = F(0), wells.H / 2
    for _ in range(16):
        mid = (lo + hi) / 2
        box = box_at(mid)
        if all(contains(model.domain, p) for p in box.vertices) and cell_is_free(
            limit, box
        ):
            lo = mid
        else:
            hi = mid
    if lo <= 0:
        raise ArithmeticError('The requested interval lacks a certified positive box')
    box = box_at(lo)
    return dict(
        interval_nm=[str(start), str(stop)],
        support_nm=[list(map(str, p)) for p in (box.lower, box.upper)],
        certified_volume_nm3=str((2 * lo) ** 3),
        minimum_original_fraction=str((2 * lo) ** 3 / base_upper),
    )


def _well(case: str) -> dict:
    model = wells.fixture(case)
    contact = wells.COLLAR_CONTACT if case == 'collar' else wells.BARE_CONTACT
    xyz = wells.ANCHORS['interlayer']
    fit_lo, fit_hi = wells._fit_interval(xyz)
    step = F(1, 256)
    # Keep the right endpoint clear of the anchor's own fit limit.
    stop = fit_lo // step * step
    inside = (contact, (contact + stop) / 2, stop)
    outside = (contact - step, (fit_hi // step + 1) * step)
    topo, _, _, _, _ = _receive(wells.build_network(model), model)
    (parent,) = [f for f in topo.values() if f.feature_type == 'pocket']
    if (
        wells.anchor_reference(replace(model, probe=contact), case, xyz)['access']
        != 'enclosed'
    ):
        raise ArithmeticError(
            'The independent reference has not certified hull closure'
        )
    base = topo.get_feature_center_volume(parent.feature_id)
    _, base_upper = wells._bounds(base['interval'], 'nm**3')
    persistent = _enclosed_box(model, xyz, contact, stop, base_upper)
    early = _enclosed_box(model, xyz, contact, contact + 3 * step, base_upper)
    radii = (*outside[:1], *inside, *outside[1:])
    profile = topo.get_probe_access_profile(
        puw.quantity(list(xyz), 'nm'),
        probe_radii=puw.quantity(list(radii), 'nm'),
        backend='python',
    )
    samples = []
    for r, sample in zip(radii, profile['samples'], strict=True):
        proof = wells.anchor_reference(replace(model, probe=r), case, xyz)
        if sample['access'] != proof['access'] or sample['fit'] != proof['fit']:
            raise ArithmeticError(f'{case} disagrees with reference access at {r} nm')
        samples.append(
            dict(
                probe_nm=str(r),
                access=sample['access'],
                result_key=sample['result_key'],
                parent=sample['feature_id'],
                feature_type=sample['feature_type'],
                from_capture=sample['from_capture'],
                region_ids=sample['region_ids'],
                openings=list(sample['openings'] or {}),
            )
        )
    return dict(
        model_sha256=model.digest,
        **persistent,
        earlier_window=early,
        interval_samples=samples[1:-1],
        outside_samples=[samples[0], samples[-1]],
    )


def study() -> dict:
    """Evaluate automatically chosen supports and anchored radius intervals."""
    reference = read_reference('edge_cavity')
    source = STUDIES / 'edge_cavity' / 'folded_mouth_frames_v1.json.gz'
    with gzip.open(source, 'rt') as stream:
        archived = json.load(stream)['profiles']
    return dict(
        schema='topomt.benchlab.wet-support-selection/1',
        planar=[
            *[
                _planar(name, controls.fixture(name)[0], score_bend=False)
                for name in controls.CASES
            ],
            *[
                _planar(name, bends.fixture(name), score_bend=True)
                for name in ('shallow', 'deep')
            ],
        ],
        corner=[
            _corner(reference, profile, archive)
            for profile, archive in zip(reference['profiles'], archived, strict=True)
        ],
        folded_source_sha256=sha256(source.read_bytes()).hexdigest(),
        wells={case: _well(case) for case in wells.CASES},
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
