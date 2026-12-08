"""Independent geometric controls for the tube, groove and two lattice transects."""

import json
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.wall_rays import along, hull_distance
from devtools.reference_validator.model import Atom, Box, Model, decode_scalar, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.boundary_volume import children
from devtools.reference_validator.verify.geometry import (
    _squared,
    cell_is_covered,
    cell_is_free,
    contains,
    segment_is_free,
    volume,
)

ROOT = Path(__file__).resolve().parents[2]
STUDIES = ROOT / 'docs/content/benchlab/synthetic'
ARTIFACTS = STUDIES / 'artifacts/local_exits_v1'
TUBE = 'straight_tube_narrow_dense'
GROOVE = 'surface_groove'
CASES = (TUBE, GROOVE, 'pathological_perfect_cube', 'pathological_jittered_cube')
PROTOCOL = json.loads((ARTIFACTS / 'protocol.json').read_bytes())
PROTOCOL_SHA = sha256((ARTIFACTS / 'protocol.json').read_bytes()).hexdigest()


def _checked_bytes(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f'Input hash mismatch for {path.name}')
    return data


def nm(angstroms: int | float) -> F:
    """Interpret a declared decimal distance in angstroms as exact nm."""
    return F(str(angstroms)) / 10


@cache
def receipt(case: str) -> dict:
    """Read the original catalog reference and check its frozen identity."""
    return json.loads(
        _checked_bytes(
            STUDIES / case / 'reference_v1.json',
            PROTOCOL[case]['reference_file_sha256'],
        )
    )


@cache
def model_for(case: str, probe_A: float) -> Model:
    """Rebuild the exact model, preserving the original received binary64 values."""
    index = PROTOCOL[case]['probes_A'].index(probe_A)
    if case == TUBE:
        folder = (
            ROOT / 'devguide/evidence/reference_validator_edge_volume_v1/original_retry'
        )
        path = folder / case / f'profile_{index}/model.json'
        return Model.from_record(
            json.loads(_checked_bytes(path, PROTOCOL[case]['model_file_sha256'][index]))
        )
    record = receipt(case)
    profile = next(p for p in record['profiles'] if p['probe_angstroms'] == probe_A)
    raw = _checked_bytes(
        ROOT / 'topomt/data/synthetic' / f'{case}.pdb', record['pdb_sha256']
    )
    radius = decode_scalar(record['atom_radius_nm'])
    rows = (s for s in raw.splitlines() if s.startswith((b'ATOM  ', b'HETATM')))
    atoms = tuple(
        Atom(i, point([float(s[k : k + 8]) / 10 for k in (30, 38, 46)]), radius)
        for i, s in enumerate(rows)
    )
    axes = tuple(zip(*(a.center for a in atoms)))
    box = Box(point(tuple(map(min, axes))), point(tuple(map(max, axes))))
    base = Model(
        atoms,
        decode_scalar(profile['probe_nm']),
        box,
        record['pdb_sha256'],
        interpretation='received_binary64_nm',
    )
    if base.digest != profile['input_box_model_sha256']:
        raise ValueError('Atomic model differs from the original catalog receipt')
    model = base.with_center_hull()
    if model.digest != profile['checked_center_hull_model_sha256']:
        raise ValueError('Hull model differs from the original catalog receipt')
    return model


def _difference(a, b):
    return tuple(y - x for x, y in zip(a, b, strict=True))


def _clip_segment(a, b, planes):
    low, high = F(0), F(1)
    delta = _difference(a, b)
    for plane in planes:
        residual = plane[3] - sum(n * x for n, x in zip(plane[:3], a, strict=True))
        slope = sum(n * x for n, x in zip(plane[:3], delta, strict=True))
        if slope > 0:
            high = min(high, residual / slope)
        elif slope < 0:
            low = max(low, residual / slope)
        elif residual < 0:
            return None
    return (along(a, delta, low), along(a, delta, high)) if low <= high else None


def tube_path(model: Model) -> list[tuple]:
    """Clip the original bent path to the actual hull and verify all segments."""
    path = STUDIES / TUBE / 'artifacts' / f'{TUBE}_v1/reference_v2_certificate.json'
    record = json.loads(_checked_bytes(path, PROTOCOL[TUBE]['path_file_sha256']))
    points = [
        point([F(x) / 10 for x in p])
        for p in record['path_candidate']['points_angstroms']
    ]
    inside: list[tuple] = []
    for a, b in zip(points, points[1:]):
        clipped = _clip_segment(a, b, domain_planes(model))
        if clipped is None:
            continue
        start, end = clipped
        if (inside and inside[-1] != start) or not segment_is_free(model, start, end):
            raise ValueError('Discontinuous or obstructed tube reference path')
        if not inside:
            inside.append(start)
        if end != start:
            inside.append(end)
    if len(inside) < 2 or not all(
        any(
            sum(n * x for n, x in zip(h[:3], p, strict=True)) == h[3]
            for h in domain_planes(model)
        )
        for p in (inside[0], inside[-1])
    ):
        raise ValueError('Tube reference path must join two hull points')
    return inside


def station_positions(case: str, path: list[tuple]) -> list[tuple]:
    """Return the seven fixed axial sections on the specified physical path."""
    positions = []
    for coordinate in PROTOCOL['station_coordinates']:
        x = nm(coordinate)
        if case == TUBE:
            a, b = next((a, b) for a, b in zip(path, path[1:]) if a[2] <= x <= b[2])
            positions.append(along(a, _difference(a, b), (x - a[2]) / (b[2] - a[2])))
        else:
            y, z = map(nm, PROTOCOL[case]['station_yz_A'])
            positions.append(point((x, y, z)))
    return positions


def _wall_cover(model):
    low = nm(PROTOCOL['axial_bands'][0][0] - PROTOCOL['axial_padding'])
    high = nm(PROTOCOL['axial_bands'][-1][-1] + PROTOCOL['axial_padding'])
    atoms = {a.source_id: a for a in model.atoms}

    @cache
    def covering_atoms(vertex):
        return {
            i
            for i, a in atoms.items()
            if _squared(a.center, vertex) <= (a.radius + model.probe) ** 2
        }

    def cover(tri, code, leaves):
        owners = set.intersection(*(covering_atoms(p) for p in tri))
        if owners:
            leaves.append([code, min(owners)])
        elif len(code) < 8:
            for i, child in enumerate(children(tri)):
                cover(child, code + str(i), leaves)
        else:
            raise ValueError('Tube side not certified within the subdivision budget')

    records = []
    for facet in model.domain.to_record()['certificate']['facets']:
        ids = facet['source_ids']
        triangle = tuple(atoms[i].center for i in ids)
        if min(p[2] for p in triangle) > high or max(p[2] for p in triangle) < low:
            continue
        leaves = []
        cover(triangle, '', leaves)
        records.append(dict(source_ids=ids, cover=leaves))
    return dict(
        facets=len(records),
        leaves=sum(len(r['cover']) for r in records),
        z_nm=[str(low), str(high)],
        triangles=records,
    )


def _prism():
    cfg = PROTOCOL[GROOVE]
    small, large = (model_for(GROOVE, r) for r in cfg['probes_A'])
    floor, top = sorted({a.center[2] for a in large.atoms})[1:]
    x0, x1 = map(nm, cfg['prism_x_A'])
    y0, y1 = map(nm, cfg['prism_y_A'])
    prism = Box(point((x0, y0, floor)), point((x1, y1, top)))
    if not all(contains(large.domain, p) for p in prism.vertices):
        raise ValueError('The stated prism leaves the original hull')
    # Every vertical segment ends on this same supporting plane.
    if not any(
        a == b == 0 and c > 0 and c * top == d for a, b, c, d in domain_planes(large)
    ):
        raise ValueError('The top plane is not on the true hull')

    def margin(atom, intervals):
        return (
            sum(
                max(lo - v, F(0), v - hi) ** 2
                for v, (lo, hi) in zip(atom.center, intervals)
            )
            - (atom.radius + large.probe) ** 2
        )

    upper_margin = min(
        margin(a, [(x0, x1), (y0, y1)]) for a in large.atoms if a.center[2] > floor
    )
    line_margin = min(
        margin(a, [(x0, x1), (F(0), F(0)), (nm(cfg['station_yz_A'][1]), top)])
        for a in large.atoms
    )
    if min(upper_margin, line_margin) <= 0:
        raise ValueError('An expanded atom may block the claimed vertical escape')
    center = tuple(map(nm, cfg['newly_free_box_center_A']))
    half = nm(cfg['newly_free_box_half_side_A'])
    box = Box(point([c - half for c in center]), point([c + half for c in center]))
    owner = next(
        (a.source_id for a in large.atoms if cell_is_covered(large, box, a.source_id)),
        None,
    )
    if (
        owner is None
        or not cell_is_free(small, box)
        or not all(contains(prism, p) for p in box.vertices)
    ):
        raise ValueError('No certified gain of habitable volume in the prism')
    return dict(
        lower_nm=list(map(str, prism.lower)),
        upper_nm=list(map(str, prism.upper)),
        probe_interval_nm=[str(small.probe), str(large.probe)],
        upper_atom_margin_nm2=str(upper_margin),
        free_strip_margin_nm2=str(line_margin),
        newly_free_box_nm=[list(map(str, p)) for p in (box.lower, box.upper)],
        newly_free_lower_volume_nm3=str(volume(box)),
        covering_atom_at_larger_probe=owner,
    )


def vertical_exit(model: Model, origin: tuple) -> tuple | None:
    """Check the straight upward route, retaining only a free physical hull exit."""
    up = point((0, 0, 1))
    distance = hull_distance(model, origin, up)
    end = along(origin, up, distance)
    return (
        end
        if distance <= nm(PROTOCOL['exit_path_range'])
        and segment_is_free(model, origin, end)
        else None
    )


def reference_study() -> dict:
    """Recompute global tube passage, lateral closure and the bounded groove proof."""
    cases = {}
    for case in CASES:
        rows = []
        for radius in PROTOCOL[case]['probes_A']:
            model = model_for(case, radius)
            path = tube_path(model) if case == TUBE else []
            stations = station_positions(case, path)
            row = dict(model_sha256=model.digest, probe_A=radius)
            if case == TUBE:
                row.update(
                    wall_cover=_wall_cover(model),
                    through_path_nm=[list(map(str, p)) for p in path],
                    local_exits=[False] * len(stations),
                )
            else:
                exits = [vertical_exit(model, p) for p in stations]
                row.update(
                    upward_endpoints_nm=[
                        list(map(str, p)) if p else None for p in exits
                    ],
                    local_exits=[True if p else None for p in exits],
                )
            rows.append(row)
        cases[case] = rows
    return dict(
        schema='topomt.benchlab.local-exits-reference/1',
        protocol_sha256=PROTOCOL_SHA,
        cases=cases,
        groove_prism=_prism(),
    )
