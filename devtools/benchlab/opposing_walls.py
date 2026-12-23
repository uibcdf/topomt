"""Measure local wall orientation and certify one trapping interval in BenchLab."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree  # type: ignore[import-untyped]

import topomt as tpm
from devtools.benchlab.curved_depressions import INPUTS, LAB, fixture
from devtools.benchlab.inferred_mouth_frame import _capture
from devtools.benchlab.local_exit_reference import GROOVE, model_for
from devtools.benchlab.open_depression_depth import DOWN, _event
from devtools.benchlab.partly_covered_groove import (
    _face_margin,
    _grids,
    _local_capacity,
    _squared_distance,
)
from devtools.benchlab.partly_covered_groove import fixture as covered_fixture
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.wall_rays import along
from devtools.benchlab.well_collar import build_network
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt import pyunitwizard as puw

CASE = LAB / 'curved_groove'
SOURCE = CASE / 'inferred_frame_v1.json.gz'
RADIUS = F('1.88')
PROBE = F('1.4')


def fixture_pair() -> tuple[np.ndarray, np.ndarray]:
    """Carve the same stepped profile into a compact well and an extruded trench."""
    grid = np.array(
        list(product(range(-28, 29, 2), range(-16, 17, 2), range(0, 19, 2))),
        dtype=float,
    )
    x, y, z = grid.T
    width = 2 + 2 * ((z - 2) // 4)
    well, trench = (
        grid[(z < 2) | (np.hypot(np.maximum(abs(x) - span, 0), y) >= width)]
        for span in (0, 12)
    )
    return well, trench


def paired_area(trench: np.ndarray) -> F:
    """Bound the positive area of free chords bracketed by opposite sides."""
    lo, hi = F('9.45'), F('15.15')
    centers = {tuple(map(int, v)) for v in trench}
    # Every point on the rectangle in the median plane admits the probe.
    distance2 = min(
        max(0, abs(x) - 12) ** 2 + y**2 + max(F(0), lo - z, z - hi) ** 2
        for x, y, z in centers
    )
    # The regular grid covers both sides of the box when the expanded
    # radius exceeds the half-diagonal of a lattice square.
    sides = set(product(range(-28, 29, 2), (-16, 16), range(0, 19, 2)))
    if not sides <= centers or not 2 < (RADIUS + PROBE) ** 2 < distance2:
        raise ArithmeticError('The proposed transverse support is unproved')
    return 24 * (hi - lo)


def orientation(normals: np.ndarray, areas: np.ndarray) -> tuple[float, float, float]:
    """Return the two projected areas and normalized horizontal anisotropy."""
    projected = areas @ abs(normals)
    moment = normals.T @ (areas[:, None] * normals)
    lo, hi = np.linalg.eigvalsh(moment)
    return float(projected[0]), float(projected[1]), float((hi - lo) / (hi + lo))


def facing_projection(
    offsets: np.ndarray, projections: np.ndarray, areas: np.ndarray
) -> tuple[float, float]:
    """Pool projected area facing a station separately on its two sides."""
    left = (offsets < 0) & (projections > 0)
    right = (offsets > 0) & (projections < 0)
    return float(areas[left] @ projections[left]), float(
        -areas[right] @ projections[right]
    )


def _unit(v: np.ndarray) -> np.ndarray:
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def _facets(level: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    faces = np.array([np.diag(s) for s in product((-1, 1), repeat=3)], dtype=float)
    for _ in range(level):
        a, b, c = faces.transpose(1, 0, 2)
        ab, bc, ca = _unit(a + b), _unit(b + c), _unit(c + a)
        faces = np.vstack(
            [
                np.stack(t, axis=1)
                for t in ((a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca))
            ]
        )
    a, b, c = faces.transpose(1, 0, 2)
    cross = np.cross(b - a, c - a)
    normals = _unit(cross) * np.sign(np.sum(cross * a, axis=1))[:, None]
    return _unit(faces.mean(axis=1)), normals, np.linalg.norm(cross, axis=1) / 2


def _wall_samples(
    coords: np.ndarray, expanded: float, low_z: float, high_z: float, level: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sample exposed atomic sphere patches in a horizontal band of a filled box."""
    lo, hi = coords.min(axis=0), coords.max(axis=0)
    if not set(product(*zip(lo, hi, strict=True))) <= set(map(tuple, coords)):
        raise ValueError('The calculation requires all box corners')
    atlas = cKDTree(coords)
    directions, normals, areas = _facets(level)
    displacements = expanded * directions
    positions, vectors, weights = [], [], []
    for c in coords[
        (coords[:, 2] > low_z - expanded) & (coords[:, 2] < high_z + expanded)
    ]:
        # A single neighbor suffices to hide a facet centroid. Skip the
        # source sphere when checking exposure against the other atoms.
        neighbors = atlas.query_ball_point(c, 2 * expanded, workers=1)
        other = coords[neighbors]
        other = other[np.any(other != c, axis=1)]
        xyz = c + displacements
        keep = (
            (low_z < xyz[:, 2])
            & (xyz[:, 2] < high_z)
            & np.all((xyz > lo) & (xyz < hi), axis=1)
        )
        if not np.any(keep):
            continue
        indices = np.flatnonzero(keep)
        if len(other):
            clearance, _ = cKDTree(other).query(xyz[indices], workers=1)
            indices = indices[clearance >= expanded - 1e-10]
        if len(indices):
            positions.append(xyz[indices, :2])
            vectors.append(normals[indices, :2])
            weights.append(areas[indices] * expanded**2)
    return np.concatenate(positions), np.concatenate(vectors), np.concatenate(weights)


def _section(model: Model, roof: tuple, transverse: tuple) -> tuple[float, float]:
    depth_event = _event(model, roof, DOWN)
    if depth_event['kind'] != 'wall':
        raise ArithmeticError('No floor along the proposed entry ray')
    depth = F(depth_event['distance_nm'][0])
    p = along(roof, DOWN, depth / 2)
    hits = (_event(model, p, v) for v in (transverse, tuple(-x for x in transverse)))
    left, right = hits
    if left['kind'] != 'wall' or right['kind'] != 'wall':
        raise ArithmeticError('The section lacks two wall hits')
    width = F(left['distance_nm'][0]) + F(right['distance_nm'][0])
    return float(10 * depth), float(10 * width)


def _geometry(model: Model) -> tuple[np.ndarray, float, float]:
    (radius,) = {atom.radius for atom in model.atoms}
    coords = 10 * np.array([a.center for a in model.atoms], dtype=float)
    return coords, float(10 * (radius + model.probe)), float(coords[:, 2].max())


def _orientation_record(normals: np.ndarray, areas: np.ndarray) -> dict:
    x, y, anisotropy = orientation(normals, areas)
    return dict(projected_wall_angstrom2=[x, y], anisotropy=anisotropy)


def _matched() -> dict:
    models = {}
    for key, xyz in zip(('well', 'trench'), fixture_pair(), strict=True):
        bounds = Box(
            point([F(float(x)) / 10 for x in xyz.min(axis=0)]),
            point([F(float(x)) / 10 for x in xyz.max(axis=0)]),
        )
        model = Model.from_spheres(
            [point([F(float(x)) / 10 for x in row]) for row in xyz],
            [RADIUS / 10] * len(xyz),
            PROBE / 10,
            domain=bounds,
        )
        roof = point((0, 0, bounds.upper[2]))
        depth, width = _section(model, roof, point((0, 1, 0)))
        top = float(10 * roof[2])
        measurements = {}
        for label, level in (('coarse', 4), ('fine', 5)):
            _, normals, areas = _wall_samples(
                xyz,
                float(RADIUS + PROBE),
                top - 0.75 * depth,
                top - 0.25 * depth,
                level,
            )
            measurements[label] = _orientation_record(normals, areas)
        models[key] = dict(
            model_sha256=model.digest,
            n_atoms=len(xyz),
            depth_angstrom=depth,
            width_angstrom=width,
            **measurements,
        )
        if key == 'trench':
            models[key]['paired_chord_area_lower_angstrom2'] = str(paired_area(xyz))
    return models


def _measure_cut(model: Model, cut: dict) -> dict:
    if model.digest != cut['model_sha256']:
        raise ArithmeticError('The measured cut differs from its archived frame')
    coords, expanded, top = _geometry(model)
    stations = []
    for section in cut['frame']['sections']:
        roof = point(list(map(F, section['roof_nm'])))
        transverse = point(list(map(F, section['normal'])))
        depth, width = _section(model, roof, transverse)
        xy, normals, areas = _wall_samples(
            coords, expanded, top - 0.75 * depth, top - 0.25 * depth, 5
        )
        center = np.array(roof[:2], dtype=float) * 10
        selected = np.linalg.norm(xy - center, axis=1) < width
        v = np.array(transverse[:2], dtype=float)
        rotated = normals[selected] @ np.column_stack(((-v[1], v[0]), v))
        weights = areas[selected]
        x, y, anisotropy = orientation(rotated, weights)
        facing = facing_projection((xy[selected] - center) @ v, rotated[:, 1], weights)
        stations.append(
            dict(
                roof_nm=section['roof_nm'],
                transverse=section['normal'],
                depth_angstrom=depth,
                width_angstrom=width,
                depth_over_width=depth / width,
                projection_ratio=y / x,
                anisotropy=anisotropy,
                inward_projection_angstrom2=list(facing),
            )
        )
    return dict(
        probe_nm=str(model.probe),
        model_sha256=model.digest,
        parent=cut['parent'],
        stations=stations,
    )


def _cell(site: tuple, sites: list[tuple], corners: list[tuple]) -> list[tuple]:
    polygon = corners
    for other in sites:
        if site == other:
            continue
        axis = tuple(2 * (b - a) for a, b in zip(site, other, strict=True))
        limit = sum(b * b - a * a for a, b in zip(site, other, strict=True))
        clipped = []
        for start, end in pairwise([*polygon, polygon[0]]):
            u, v = (
                sum(a * b for a, b in zip(axis, p, strict=True)) - limit
                for p in (start, end)
            )
            if u <= 0:
                clipped.append(start)
            if u * v < 0:
                clipped.append(
                    tuple(
                        a + (b - a) * u / (u - v)
                        for a, b in zip(start, end, strict=True)
                    )
                )
        polygon = clipped
    return polygon


def _roof_limit(model: Model) -> tuple[F, tuple]:
    if not isinstance(model.domain, Box):
        raise ValueError('The roof certificate requires a box')
    lo, hi = model.domain.lower, model.domain.upper
    a, b = lo[:2]
    c, d = hi[:2]
    corners = [(a, b), (c, b), (c, d), (a, d)]
    sites = [atom.center[:2] for atom in model.atoms if atom.center[2] == hi[2]]
    area = F(0)
    best: tuple[F, tuple] = F(-1), ()
    for site in sites:
        poly = _cell(site, sites, corners)
        area += sum(x * v - y * u for (x, y), (u, v) in pairwise([*poly, poly[0]])) / 2
        best = max(
            best,
            max(
                (sum((p - i) ** 2 for p, i in zip(q, site, strict=True)), q)
                for q in poly
            ),
        )
    if area != (c - a) * (d - b):
        raise ArithmeticError('The Voronoi polygons do not account for the roof')
    return best[0], point((*best[1], hi[2]))


def _escape() -> dict:
    deep = fixture('deep')
    x, y, z = _grids(deep)
    sides = [
        *(
            _face_margin(deep, (y, z), 0, u, ((y[0], y[-1]), (z[0], z[-1])))
            for u in (x[0], x[-1])
        ),
        *(
            _face_margin(deep, (x, z), 1, v, ((x[0], x[-1]), (z[0], z[-1])))
            for v in (y[0], y[-1])
        ),
        _face_margin(deep, (x, y), 2, z[0], ((x[0], x[-1]), (y[0], y[-1]))),
    ]
    roof_distance2, roof = _roof_limit(deep)
    q = point((*roof[:2], (z[-1] + z[-2]) / 2))
    fit2 = _squared_distance(deep, q, q)
    if min(sides) <= 0 or not fit2 > roof_distance2 == _squared_distance(deep, q, roof):
        raise ArithmeticError(
            'The point does not certify the proposed trapping interval'
        )
    radii = (0.14, 0.585, 0.5851, 0.6, 0.6075)
    reference = []
    for r in radii:
        model = replace(deep, probe=F(r))
        if segment_is_free(model, q, roof):
            reference.append('open')
        elif (
            point_is_free(model, q)
            and (model.atoms[0].radius + model.probe) ** 2 >= roof_distance2
        ):
            reference.append('enclosed')
        elif not point_is_free(model, q):
            reference.append('excluded')
        else:
            raise ArithmeticError(
                'The reference cannot decide escape for a requested radius'
            )
    path = LAB / INPUTS['deep'][0] / 'input.pdb'
    topo = tpm.get_topography(
        str(path),
        method='dfnd',
        probe_radius=puw.quantity(radii[0], 'nm'),
        min_size=0,
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
        backend='python',
        workers=1,
    )
    _check_model(topo.dfnd, deep)
    profile = topo.get_probe_access_profile(
        puw.quantity(list(map(float, q)), 'nm'),
        probe_radii=puw.quantity(radii, 'nm'),
        backend='python',
    )
    public = [
        dict(access=s['access'], feature_type=s['feature_type'])
        for s in profile['samples']
    ]
    if [s['access'] for s in public] != reference:
        raise ArithmeticError('Strict DFND and the independent reference disagree')
    escape, fit = (
        sqrt(float(d2)) - float(deep.atoms[0].radius) for d2 in (roof_distance2, fit2)
    )
    return dict(
        model_sha256=deep.digest,
        position_nm=list(map(str, q)),
        roof_distance2_nm2=str(roof_distance2),
        fit_distance2_nm2=str(fit2),
        escape_limit_nm=escape,
        fit_limit_nm=fit,
        probe_radii_nm=list(radii),
        public=public,
        compatibility_occlusion=_local_capacity(path, deep.probe)[0]['occlusion'],
    )


def study() -> dict:
    """Replay the matched control, section panel and exact escape check."""
    with gzip.open(SOURCE, 'rt') as stream:
        panel = json.load(stream)
    sources = dict(
        shallow=fixture('shallow'),
        deep=fixture('deep'),
        straight=model_for(GROOVE, 1.4),
    )
    cuts = {
        key: [
            _measure_cut(replace(source, probe=F(probe)), cut)
            for probe, cut in panel['models'][key]['cuts'].items()
        ]
        for key, source in sources.items()
    }
    _, covered = covered_fixture()
    covered = replace(covered, probe=F(0.14))
    cut = _capture(build_network(covered), covered, 'python')
    cut['model_sha256'] = covered.digest
    cuts['covered'] = [_measure_cut(covered, cut)]
    exposure = [F(p[0]) for p in cut['frame']['path_nm']]
    return dict(
        schema='topomt.benchlab.opposing-walls/1',
        frame_archive_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        matched=_matched(),
        section_panels=cuts,
        deep_escape=_escape(),
        covered_frame_x_interval_nm=list(map(str, (min(exposure), max(exposure)))),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    args.output.write_text(json.dumps(study(), indent=2, sort_keys=True) + '\n')
