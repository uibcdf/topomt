"""Independent paths and separating surfaces for the three-terminal tube."""

import json
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.reference_validator.model import Model, decode_point, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.boundary_volume import children
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from devtools.reference_validator.verify.polytope import _evaluate

ROOT = Path(__file__).resolve().parents[2]
LAB = ROOT / 'docs/content/benchlab/synthetic'
Y, BEND = 'branched_tube_y', 'curved_tube_120'
ARTIFACTS = LAB / Y / 'junction_v1'
PROTOCOL_BYTES = (ARTIFACTS / 'protocol.json').read_bytes()
PROTOCOL = json.loads(PROTOCOL_BYTES)
PROTOCOL_SHA = sha256(PROTOCOL_BYTES).hexdigest()
BANDS = [(F(a, 10), F(b, 10)) for a, b in PROTOCOL['bands_A']]


@cache
def input_profile(case: str) -> tuple[Model, dict]:
    """Check the original input and independent profile before reading witnesses."""
    cfg = PROTOCOL['inputs'][case]
    raw = (LAB / case / 'reference_v1.json').read_bytes()
    data = json.loads(raw)
    if (
        sha256(raw).hexdigest() != cfg['reference_sha256']
        or data['pdb_sha256'] != cfg['pdb_sha256']
    ):
        raise ValueError('Independent geometry differs from the frozen protocol')
    profile = next(
        p for p in data['profiles'] if p['probe_angstroms'] == cfg['probe_A']
    )
    return catalog_hull_model(
        ROOT / 'topomt/data/synthetic' / f'{case}.pdb', data, profile
    ), profile


def _clip(polygon, plane):
    """Intersect a closed convex polygon (possibly degenerate) with a halfspace."""
    if not polygon:
        return []
    result = []
    previous = polygon[-1]
    before = _evaluate(plane, previous)
    for p in polygon:
        after = _evaluate(plane, p)
        if (before < 0 < after) or (after < 0 < before):
            t = before / (before - after)
            result.append(
                point([a + t * (b - a) for a, b in zip(previous, p, strict=True)])
            )
        if after <= 0:
            result.append(p)
        previous, before = p, after
    return list(dict.fromkeys(result))


def _separators(model):
    extent = max(abs(v) for atom in model.atoms for v in atom.center[:2])
    z = [a.center[2] for a in model.atoms]
    for name, (x, y) in (
        ('east_north', (1, 1)),
        ('north_west', (-1, 1)),
        ('east_west', (0, -1)),
    ):
        polygon = [
            point((t * x, t * y, h))
            for t, h in ((0, min(z)), (extent, min(z)), (extent, max(z)), (0, max(z)))
        ]
        for plane in domain_planes(model):
            polygon = _clip(polygon, plane)
        yield name, polygon


def _cube_exterior(center, radius):
    for i in range(3):
        for sign in (-1, 1):
            normal = [0, 0, 0]
            normal[i] = -sign
            yield (*normal, -sign * center[i] - radius)


def _wall_cover(model, center, radius):
    @cache
    def owners(p):
        return {
            a.source_id
            for a in model.atoms
            if _squared(p, a.center) <= (model.probe + a.radius) ** 2
        }

    def cover(tri, code, record):
        vertices = [owners(p) for p in tri]
        common = set.intersection(*vertices)
        if common:
            record.append([code, min(common)])
            return None
        for p, atoms in zip(tri, vertices, strict=True):
            if not atoms:
                return dict(status='free_separator_point', point_nm=list(map(str, p)))
        if len(code) == 8:
            return dict(
                status='subdivision_unresolved',
                triangle_nm=[list(map(str, p)) for p in tri],
            )
        for i, sub in enumerate(children(tri)):
            failure = cover(sub, code + str(i), record)
            if failure:
                return failure
        return None

    records = []
    for name, sheet in _separators(model):
        for face, outside in enumerate(_cube_exterior(center, radius)):
            polygon = _clip(sheet, outside)
            if not polygon:
                continue
            if len(polygon) < 3:
                polygon += [polygon[-1]] * (3 - len(polygon))
            for i in range(1, len(polygon) - 1):
                tri = (polygon[0], polygon[i], polygon[i + 1])
                record = dict(
                    sheet=name,
                    cube_face=face,
                    triangle_nm=[list(map(str, p)) for p in tri],
                    leaves=[],
                )
                records.append(record)
                failure = cover(tri, '', record['leaves'])
                if failure:
                    return dict(
                        **failure, sheet=name, cube_face=face, triangles=records
                    )
    return dict(status='proved', triangles=records)


def cube_extent(p: tuple, center: tuple) -> F:
    """Return the smallest Cartesian cube half-width containing a point, in nm."""
    return max(abs(x - y) for x, y in zip(p, center, strict=True))


def y_separation(center: tuple) -> dict:
    """Independently check the three named terminal corridors around a given center.

    Every path between distinct angular sectors has to meet a separating
    half-plane. Cover all three sheets outside the inner cube. The original
    connected openings lie wholly beyond the outer cube, and each has a
    strictly free segment crossing every tested shell from the reference origin.
    """
    model, ref = input_profile(Y)
    pts = {k: decode_point(a['point']) for k, a in ref['anchors'].items()}
    origin = pts.pop('junction')
    inner, outer = min(a for a, _ in BANDS), max(b for _, b in BANDS)
    cover = _wall_cover(model, center, inner)
    ends = {k: list(map(str, v)) for k, v in pts.items()}
    origin_inside = cube_extent(origin, center) < inner
    segments = {
        k: segment_is_free(model, origin, p) and cube_extent(p, center) > outer
        for k, p in pts.items()
    }
    # Only planes supporting the three complete openings matter here. The
    # reference numbers its actual planes by index in this profile.
    (openings,) = (r['openings'] for r in ref['regions'])
    gaps = []
    terminal_patches = set()
    matched_openings = set()
    for name, p in pts.items():
        x, y, _ = p
        sector = (
            'north'
            if y > abs(x)
            else 'east'
            if x > max(F(0), y)
            else 'west'
            if -x > max(F(0), y)
            else None
        )
        if sector != name:
            raise ValueError('Held-out end is outside its reference angular sector')
        planes_at_end = {
            i
            for i, plane in enumerate(ref['hull_planes'])
            if _evaluate(tuple(map(int, plane)), p) == 0
        }
        matches = [
            i
            for i, indices in enumerate(openings)
            if planes_at_end.intersection(indices)
        ]
        if (
            len(matches) != 1
            or ref['anchors'][name]['boundary_patch_id'] in terminal_patches
        ):
            raise ValueError(
                'Held-out end lacks a distinct connected reference opening'
            )
        terminal_patches.add(ref['anchors'][name]['boundary_patch_id'])
        matched_openings.add(matches[0])
        for plane_id in openings[matches[0]]:
            plane = tuple(map(int, ref['hull_planes'][plane_id]))
            gap = -_evaluate(plane, center) - outer * sum(abs(x) for x in plane[:3])
            gaps.append((plane_id, gap))
    proved = (
        cover['status'] == 'proved'
        and origin_inside
        and all(segments.values())
        and len(terminal_patches)
        == len(matched_openings)
        == ref['reference_openings']
        == 3
        and min(x for _, x in gaps) > 0
    )
    return dict(
        status='proved' if proved else 'unresolved',
        center_nm=list(map(str, center)),
        inner_nm=str(inner),
        outer_nm=str(outer),
        cover=cover,
        origin_inside=origin_inside,
        terminal_sectors=sorted(pts),
        endpoints_nm=ends,
        free_segments_beyond_cube=segments,
        opening_plane_gaps=[[i, str(g)] for i, g in sorted(set(gaps))],
    )


def reference_study() -> dict:
    """Replay the blinded study's independent physical controls on the original inputs."""
    y, profile = input_profile(Y)
    bend, b = input_profile(BEND)
    route = [decode_point(p) for p in b['checked_paths']['bend']['points_nm']]
    free = [segment_is_free(bend, a, z) for a, z in zip(route, route[1:])]
    return dict(
        schema='topomt.benchlab.junction-reference/1',
        protocol_sha256=PROTOCOL_SHA,
        model_sha256={Y: y.digest, BEND: bend.digest},
        y_separation=y_separation(
            decode_point(profile['anchors']['junction']['point'])
        ),
        bend=dict(
            free_segments=sum(free),
            segment_count=len(free),
            end_chord_free=segment_is_free(bend, route[0], route[-1]),
            route_nm=[list(map(str, p)) for p in route],
        ),
    )
