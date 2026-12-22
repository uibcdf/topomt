"""Enclose the full dry probe-body union of a verified route-window piece."""

import argparse
import gzip
import json
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter
from typing import Literal

from devtools.benchlab import local_exit_reference as local
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.public_section_exits import _snapshot
from devtools.benchlab.route_window_policy import _coordinates
from devtools.benchlab.slab_probe_body import (
    _case_sources,
    _dry_certificate,
    _selected_slab,
    _six_volume,
)
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
)
from topomt.dfnd._sweep import _sum_bounds
from topomt.dfnd.core.beach import _mean, _nearest
from topomt.dfnd.core.probe_regions import along, height
from topomt.dfnd.core.shore_reach import _GRID
from topomt.dfnd.dry_sweep import _dry_cells
from topomt.dfnd.past_beach import _assign_candidates, _survey, _targets
from topomt.dfnd.slab_boundary import _selected_parts

PROTOCOL = local.ROOT / 'devguide/DFND/slab_past_beach_protocol.md'
PROTOCOL_SHA = '05aaba8af072c45a915c8840f3a5e1e6d61df210df5b725560a443b0b7e23952'
BODY = local.ARTIFACTS / 'slab_probe_body_v1.json.gz'
BODY_SHA = '428b72e243e78458431c94dc172a9aa6ba2ff8c43a8dd8fcc06fcc032ce7d33b'


def _intersect_witnesses(bounds, witnesses):
    """Strengthen each cell's lower bound with another proof of the same union."""
    combined = bounds.copy()
    for tid, certified in witnesses.items():
        if tid not in bounds:
            raise ArithmeticError('A certified placement is outside the dry partition')
        lo, hi = bounds[tid]
        if certified > hi:
            raise ArithmeticError(
                f'Dry witness {tid} exceeds the swept-volume upper bound'
            )
        combined[tid] = max(lo, certified), hi
    return combined


def _in_source(model, center, access, caps, side, selected):
    p = access.scaled(center)
    return (
        point_is_free(model, center)
        and all(height(cap, p) <= 0 for cap in caps)
        and side.locate(p) == selected
    )


def _prior_witnesses(model, access, caps, side, selected, targets, frozen):
    witnesses = {}
    scale = access.atlas.scale
    for key, row in frozen['dry_certificates'].items():
        tid = int(key)
        if tid not in targets:
            raise ArithmeticError('A frozen witness is outside the dry partition')
        shore = frozen['shores'][str(row['shore_id'])]
        center = point(list(map(F, shore['center_nm'])))
        subset = tuple(point(list(map(F, p))) for p in row['subset_nm'])
        domain = Tetrahedron(
            tuple(point([F(x, scale) for x in q]) for q in targets[tid])
        )
        volume = _six_volume(subset) / 6
        if (
            not _in_source(model, center, access, caps, side, selected)
            or shore['dry_tetrahedron_id'] != tid
            or volume <= 0
            or volume != F(row['lower_nm3'])
            or any(
                not contains(domain, q) or _squared(center, q) >= model.probe**2
                for q in subset
            )
        ):
            raise ArithmeticError(
                f'Frozen witness {tid} has a different geometric support'
            )
        witnesses[tid] = volume
    if sum(witnesses.values()) != F(frozen['past_beach_lower_nm3']):
        raise ArithmeticError(
            'The frozen dry-volume sum does not match its certificates'
        )
    return witnesses


def _inner_points(clouds):
    for cloud in clouds:
        yield from cloud.inner
        yield from _inner_points(cloud.children)


def _shoreless_placement(
    model, access, caps, side, selected, vertices, dry_ids, clouds
):
    atlas = access.atlas
    scale = atlas.scale
    raw = sorted(set(_inner_points(clouds)))
    if not raw:
        return None
    centroid = _mean(vertices)
    center_grid = tuple(v * _GRID * scale for v in centroid)
    faces = tuple(atlas.planes(dry_ids).items())
    faces_nm = [
        (plane[0], tuple(point([F(x, scale) for x in atlas.xyz[i]]) for i in face))
        for face, plane in faces
    ]
    radius2 = model.probe**2
    for p in sorted(raw, key=lambda p: _squared(p, center_grid))[:64]:
        center = point([F(v, _GRID * scale) for v in p])
        nearest = min(
            (_nearest(center, polygon, normal) for normal, polygon in faces_nm),
            key=lambda q: _squared(q, center),
        )
        dist2 = _squared(center, nearest)
        if dist2 >= radius2 or not _in_source(
            model, center, access, caps, side, selected
        ):
            continue
        farther = _squared(center, centroid) - dist2
        step = (
            min(F(1, 2), (radius2 - dist2) / (2 * farther)) if farther > 0 else F(1, 2)
        )
        interior = along(nearest, centroid, step)
        subset, lower = _dry_certificate(vertices, center, interior, model.probe)
        return dict(
            center_nm=list(map(str, center)),
            subset_nm=_coordinates(subset),
            lower_nm3=str(lower),
        )
    return None


def _pack_bounds(pair):
    return list(map(str, pair))


def _dry_report(dry, shores, survey, witnessed):
    bounds = _intersect_witnesses(survey['bounds'], witnessed)
    union = _sum_bounds(bounds.values())
    rows = {}
    for tid, (lo, hi) in bounds.items():
        rows[tid] = dict(
            atom_indices=list(dry[tid]),
            shore_ids=sorted(shores.get(tid, ())),
            depth=survey['levels'][tid],
            volume_nm3=str(survey['sizes'][tid]),
            swept_nm3=_pack_bounds((lo, hi)),
            reach='reached' if lo else 'unresolved' if hi else 'excluded',
        )
    return dict(
        cells=rows,
        swept_nm3=_pack_bounds(union),
        dry_volume_nm3=str(survey['dry_volume']),
        with_shore_nm3=_pack_bounds(
            _sum_bounds(v for i, v in bounds.items() if i in shores)
        ),
        without_shore_nm3=_pack_bounds(
            _sum_bounds(v for i, v in bounds.items() if i not in shores)
        ),
        target_width_nm3=str(survey['target']),
        width_status='met' if union[1] - union[0] <= survey['target'] else 'unresolved',
        refinements=survey['refinements'],
        undecided=sorted(i for i, (lo, hi) in bounds.items() if not lo and hi),
    )


def _observe(
    topo,
    model,
    station,
    axis,
    lower,
    upper,
    backend,
    frozen,
    depth,
    source_depth,
    max_steps,
):
    before = _snapshot(topo)
    access, description, caps, piece, (side, cells, selected) = _selected_slab(
        topo, station, axis, lower, upper, backend
    )
    matches = dict(
        state=before,
        model_sha256=model.digest,
        station_nm=list(map(str, station)),
        slab=description,
        opening_ids=sorted(piece['openings']),
        probe_nm=str(model.probe),
    )
    for field, value in matches.items():
        if value != frozen[field]:
            raise ArithmeticError(
                f'Volume source {field} differs from the frozen body study'
            )
    if piece['unresolved_hull_points']:
        raise ArithmeticError('Slab opening ownership differs from the body study')
    atlas, network = access.atlas, access.data.network
    dry = _dry_cells(access.data, access.context['result_key'])
    shores = defaultdict(list)
    for pid, (_, tid, _, _) in access.shores[0].items():
        shores[tid].append(pid)
    targets = _targets(access.data, atlas, dry)
    witnessed = _prior_witnesses(model, access, caps, side, selected, targets, frozen)
    parts = _selected_parts(side, cells, selected)
    sources = ((part[1], (selected,), (part,)) for part in parts)
    radius = model.probe * atlas.scale
    clouds = _assign_candidates(atlas, sources, targets, radius, source_depth)
    survey = _survey(targets, clouds, radius, atlas.scale, depth, max_steps, None)
    new = {}
    for tid, (lo, _) in survey['bounds'].items():
        if not lo or tid in shores:
            continue
        vertices = tuple(point([F(x, atlas.scale) for x in p]) for p in targets[tid])
        ids = tuple(sorted(map(int, network.tetra_atoms[tid])))
        witness = _shoreless_placement(
            model, access, caps, side, selected, vertices, ids, clouds[tid]
        )
        if witness:
            new[tid] = witness
            witnessed[tid] = F(witness['lower_nm3'])
    if _snapshot(topo) != before:
        raise ArithmeticError('The volume query changed the captured Topography')
    return dict(
        matches,
        **_dry_report(dry, shores, survey, witnessed),
        feature_id=frozen['feature_id'],
        shoreless_witnesses=new,
        targets_with_candidates=sum(bool(v) for v in clouds.values()),
    )


def replay(backend: Literal['python', 'rust'], depth=6, source_depth=1, max_steps=16):
    """Bound the complete dry union for the two frozen center pieces."""
    local._checked_bytes(PROTOCOL, PROTOCOL_SHA)
    frozen = json.loads(gzip.decompress(local._checked_bytes(BODY, BODY_SHA)))['cases']
    results = {}
    start = perf_counter()
    for name, topo, model, station, axis, lower, upper in _case_sources(backend):
        result = _observe(
            topo,
            model,
            station,
            axis,
            lower,
            upper,
            backend,
            frozen[name],
            depth,
            source_depth,
            max_steps,
        )
        results[name] = result
        print(
            name,
            len(result['cells']),
            len(result['undecided']),
            f'{[float(F(v) * 1000) for v in result["swept_nm3"]]} Å³',
            f'{perf_counter() - start:.2f}s',
            flush=True,
        )
        start = perf_counter()
    return dict(
        schema='topomt.benchlab.slab-past-beach/1',
        protocol_sha256=PROTOCOL_SHA,
        body_sha256=BODY_SHA,
        depth=depth,
        source_depth=source_depth,
        max_steps=max_steps,
        cases=results,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), required=True)
    parser.add_argument('--depth', type=int, default=6)
    parser.add_argument('--source-depth', type=int, default=1)
    parser.add_argument('--max-steps', type=int, default=16)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a fresh output path')
    if min(args.depth, args.source_depth, args.max_steps) < 0:
        parser.error('Refinement budgets must be nonnegative')
    _write(
        args.output, replay(args.backend, args.depth, args.source_depth, args.max_steps)
    )
