"""Certify a trapped lobe while a second lobe still communicates with the exterior."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from devtools.benchlab import well_collar as wells
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import (
    cell_is_free,
    contains,
    segment_is_free,
    volume,
)
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.probe_regions import dot, sub

H = wells.H
BASE = wells.BASE
CLOSE = wells.COLLAR_CONTACT
STOP = F(31, 256)
Point = tuple[F, F, F]


def fixture() -> Model:
    """Two wells connected by one buried passage in a filled lattice."""
    left = {(-2, 0, z) for z in (0, 1, 2)}
    right = {(2, 0, z) for z in (0, 1, 2)}
    passage = {(x, 0, 1) for x in (-1, 0, 1)}
    collar = {(-2 + x, y, 2) for x, y in ((-1, 0), (1, 0), (0, -1), (0, 1))}
    gate = {(0, y, 1 + z) for y, z in ((-1, 0), (1, 0), (0, -1), (0, 1))}
    sites = [
        pos
        for pos in product(range(-4, 5), range(-2, 3), range(-1, 3))
        if pos not in left | right | passage
    ]
    domain = Box(point((-4 * H, -2 * H, -H)), point((4 * H, 2 * H, 2 * H)))
    return Model.from_spheres(
        [point([k * H for k in site]) for site in sites],
        [wells.COLLAR_RADIUS if p in collar | gate else wells.RADIUS for p in sites],
        BASE,
        domain=domain,
    )


def _cover(model: Model, axis: int, value: int, first: range, second: range) -> int:
    radii = {atom.center: (atom.radius + model.probe) ** 2 for atom in model.atoms}
    i, j = (k for k in range(3) if k != axis)

    def position(u: F | int, v: F | int) -> Point:
        xyz = [F(value) * H] * 3
        xyz[i], xyz[j] = u * H, v * H
        return point(xyz)

    def covered(center: Point, *vertices: Point) -> bool:
        return center in radii and all(
            dot(t := sub(vertex, center), t) <= radii[center] for vertex in vertices
        )

    count = 0
    for u, v in product(first, second):
        mx, my = F(u) + F(1, 2), F(v) + F(1, 2)
        center = position(mx, my)
        for x, y in product((u, u + 1), (v, v + 1)):
            corner = position(x, y)
            edge_x, edge_y = position(mx, y), position(x, my)
            if not covered(corner, edge_x, edge_y, center) and not (
                covered(position(2 * mx - x, y), corner, edge_x, center)
                and covered(position(x, 2 * my - y), corner, edge_y, center)
            ):
                raise ArithmeticError(
                    f'Uncovered tile quadrant on plane {axis}={value}'
                )
            count += 1
    return count


def study() -> dict:
    """Compare exact separator and path proofs with public DFND access on one mesh."""
    model = fixture()
    left, right = (point((x, 0, H / 2)) for x in (-2 * H, 2 * H))
    tops = [point((p[0], 0, 2 * H)) for p in (left, right)]
    bridge = [point((p[0], 0, H)) for p in (left, right)]
    if not all(
        segment_is_free(model, a, b)
        for a, b in zip((left, bridge[0], bridge[1]), (*bridge, right), strict=True)
    ) or not all(
        segment_is_free(model, p, q) for p, q in zip((left, right), tops, strict=True)
    ):
        raise ArithmeticError('The original open component lacks a common exact path')
    closed = replace(model, probe=CLOSE)
    faces = (
        (0, -4, range(-2, 2), range(-1, 2)),
        (0, 0, range(-2, 2), range(-1, 2)),
        (1, -2, range(-4, 0), range(-1, 2)),
        (1, 2, range(-4, 0), range(-1, 2)),
        (2, -1, range(-4, 0), range(-2, 2)),
        (2, 2, range(-4, 0), range(-2, 2)),
    )
    planes = [
        dict(axis=a, level_nm=str(v * H), quadrants=_cover(closed, a, v, i, j))
        for a, v, i, j in faces
    ]
    last = replace(model, probe=STOP)
    half = F(1, 64)
    box = Box(point([x - half for x in left]), point([x + half for x in left]))
    if (
        not all(p[0] < 0 and contains(model.domain, p) for p in box.vertices)
        or not cell_is_free(last, box)
        or not segment_is_free(last, right, tops[1])
    ):
        raise ArithmeticError('The fixed enclosed box or the open path lacks clearance')
    network = wells.build_network(model)
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=float(BASE),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        min_size=0,
        workers=1,
        backend='python',
    )
    topo = _topography_from_dfnd_result(None, network, raw)
    _check_model(getattr(topo, 'dfnd'), model)
    radii = (BASE, CLOSE, (CLOSE + STOP) / 2, STOP)
    profiles = {}
    for name, p in (('left', left), ('right', right)):
        report = topo.get_probe_access_profile(
            puw.quantity(list(p), 'nm'),
            probe_radii=puw.quantity(list(radii), 'nm'),
            backend='python',
        )
        rows = []
        for i, (r, sample) in enumerate(zip(radii, report['samples'], strict=True)):
            expected = 'enclosed' if name == 'left' and i else 'open'
            if sample['access'] != expected or sample['fit'] != 'free':
                raise ArithmeticError(
                    f'DFND disagrees with the independent {name} proof at {r} nm'
                )
            rows.append(
                dict(
                    probe_nm=str(r),
                    access=sample['access'],
                    component_id=sample['component_id'],
                    feature_id=sample['feature_id'],
                    feature_type=sample['feature_type'],
                    result_key=sample['result_key'],
                    mouth_ids=[
                        o['mouth_id'] for o in (sample['openings'] or {}).values()
                    ],
                )
            )
        profiles[name] = rows
    if profiles['left'][0]['component_id'] != profiles['right'][0]['component_id']:
        raise ArithmeticError(
            'DFND disagrees with the exact path between the original lobes'
        )
    return dict(
        schema='topomt.benchlab.local-wet-closure/1',
        model_sha256=model.digest,
        atoms=len(model.atoms),
        covered_planes=planes,
        interval_nm=[str(CLOSE), str(STOP)],
        persistent_enclosed_nm3=str(volume(box)),
        box_nm=[list(map(str, p)) for p in (box.lower, box.upper)],
        right_exit_nm=[list(map(str, p)) for p in (right, tops[1])],
        profiles=profiles,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
