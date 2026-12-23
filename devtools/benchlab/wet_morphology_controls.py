"""Qualify a local width-versus-depth comparison on reserved atom-box controls."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from itertools import product
from math import ceil, floor
from pathlib import Path

from devtools.benchlab.bent_course_recovery import _receive
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.interior_groove_course import paired_spans
from devtools.benchlab.partly_covered_groove import _squared_distance
from devtools.benchlab.well_collar import build_network
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import contains, volume
from topomt.dfnd import region_graph
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd._channel_geometry import squared
from topomt.dfnd.core.probe_regions import dot, sub

PITCH = F(5, 16)
RADIUS = F(0.188)
PROBES = (F(0.14), F(0.16))
EPS = F(1, 10_000)
CASES = ('wide', 'narrow', 'compact', 'stepped_floor', 'transition')
Point = tuple[F, F, F]
Bounds = tuple[F, F]


def rectangle_distance_squared(p: Point, a: Point, b: Point, c: Point) -> F:
    """Exact distance from a point to the rectangle with adjacent edges AB and AC."""
    u, v = sub(b, a), sub(c, a)
    su, sv = dot(u, u), dot(v, v)
    if not su or not sv or dot(u, v):
        raise ValueError('Expected two nonzero orthogonal edges')
    d = sub(p, a)
    s = max(F(0), min(F(1), dot(d, u) / su))
    t = max(F(0), min(F(1), dot(d, v) / sv))
    q = tuple(x + s * y + t * z for x, y, z in zip(a, u, v, strict=True))
    return squared(p, q)


def development_shape(depth: Bounds, width: Bounds, long_support: bool) -> str:
    """Read strictly separated depth and width intervals on a measured support."""
    if not long_support:
        return 'unresolved'
    if depth[1] < width[0]:
        return 'groove_candidate'
    if depth[0] > width[1]:
        return 'cleft_candidate'
    return 'unresolved'


def fixture(name: str) -> tuple[Model, int, list[tuple[Bounds, int]]]:
    """Construct a held-out compact well and four elongated open cuts."""
    if name not in CASES:
        raise ValueError('Unknown test geometry')
    bank = 3 if name == 'wide' else 2
    extent = 4 if name == 'compact' else 7
    end = 2 if name == 'compact' else 6
    domain = Box(
        point((-extent * PITCH, -4 * PITCH, 0)),
        point((extent * PITCH, 4 * PITCH, 5 * PITCH)),
    )
    cubes = []
    for i, j, k in product(range(-extent, extent + 1), range(-4, 5), range(6)):
        bottom = 3 if name == 'stepped_floor' and i < 0 else 1
        if name == 'transition':
            bottom = 2
        if abs(i) < end and abs(j) < bank and k > bottom:
            continue
        cubes.append(point((i * PITCH, j * PITCH, k * PITCH)))
    model = Model.from_spheres(cubes, [RADIUS] * len(cubes), PROBES[0], domain=domain)
    strips: list[tuple[Bounds, int]]
    if name == 'compact':
        strips = [((F(-1, 8), F(1, 8)), 1)]
    elif name == 'stepped_floor':
        strips = [((F(-11, 8), F(-7, 16)), 3), ((F(7, 16), F(11, 8)), 1)]
    elif name == 'transition':
        strips = [((F(-11, 8), F(11, 8)), 2)]
    else:
        strips = [((F(-11, 8), F(11, 8)), 1)]
    return model, bank, strips


def _nearest_indices(span: Bounds) -> range:
    return range(ceil(span[0] / PITCH - F(1, 2)), floor(span[1] / PITCH + F(1, 2)) + 1)


def certify_strip(model: Model, x: Bounds, floor: int, bank: int) -> dict:
    """Bound depth and width throughout a strip with an open rectangular prism."""
    if not isinstance(model.domain, Box):
        raise ValueError('The controls require a center box')
    roof = model.domain.upper[2]
    atoms = {a.center for a in model.atoms}
    r = RADIUS + model.probe
    floor_height = floor * PITCH
    halfstep2 = (PITCH / 2) ** 2
    # Floor atoms at y = 0 guarantee a wall along every vertical ray.
    nearest_x = _nearest_indices(x)
    if any((i * PITCH, 0, floor_height) not in atoms for i in nearest_x):
        raise ArithmeticError('A floor site required by the depth bound is absent')
    lower_clear = roof - floor_height - r - EPS
    depth = (lower_clear, roof - floor_height - _sqrt(r * r - halfstep2, 96).lower)
    center_depths = (roof - depth[1] / 2, roof - depth[0] / 2)
    # A bank is fully repeated over the nearest lattice rows of the whole band.
    y = bank * PITCH
    if any(
        (i * PITCH, side * y, k * PITCH) not in atoms
        for side, i, k in product((-1, 1), nearest_x, _nearest_indices(center_depths))
    ):
        raise ArithmeticError('The certified width needs both full bank rows')
    y_free = y - r - EPS
    y_wall = y - _sqrt(r * r - 2 * halfstep2, 96).lower
    if min(depth) <= 0 or not 0 < y_free < y_wall:
        raise ArithmeticError('The proposed measured strip is empty or inverted')
    prism = Box(
        point((x[0], -y_free, center_depths[0])),
        point((x[1], y_free, center_depths[1])),
    )
    upper = point((x[1], y_free, roof))
    lower_center = point((x[0], 0, roof - depth[0]))
    upper_center = point((x[1], 0, roof))
    if (
        not all(
            contains(model.domain, p) for p in (*prism.vertices, upper, lower_center)
        )
        or _squared_distance(model, prism.lower, upper) <= r * r
        or _squared_distance(model, lower_center, upper_center) <= r * r
    ):
        raise ArithmeticError(
            'The proposed free prism or depth lower bound is obstructed'
        )
    width = 2 * y_free, 2 * y_wall
    along_course = x[1] - x[0]
    return dict(
        depth_nm=list(map(str, depth)),
        width_nm=list(map(str, width)),
        ratio=list(map(str, (depth[0] / width[1], depth[1] / width[0]))),
        trial_shape=development_shape(depth, width, along_course > width[1]),
        prism_nm=[list(map(str, a)) for a in (prism.lower, prism.upper)],
        volume_nm3=str(volume(prism)),
        vertices=prism.vertices,
    )


def _observe(
    network, model: Model, bank: int, strips: list[tuple[Bounds, int]]
) -> dict:
    topo, data, graph, component, _ = _receive(network, model)
    (oid,) = component['opening_ids']
    (parent,) = [f for f in topo.values() if f.feature_type == 'pocket']
    mouth = topo.get_feature_depth_profile(parent.feature_id)['openings'][oid][
        'mouth_id'
    ]
    atlas = region_graph._probe_atlas(data.network, float(model.probe), 'python')
    lookup = _AnchorLookup(data, graph, atlas)
    observations = []
    for span, floor_layer in strips:
        evidence = certify_strip(model, span, floor_layer, bank)
        samples = [lookup.locate(p) for p in evidence.pop('vertices')]
        if any(
            row['component_id'] != component['id'] or row['access'] != 'open'
            for row in samples
        ):
            raise ArithmeticError('The free prism disagrees with the strict parent')
        observations.append(evidence)
    return dict(
        probe_nm=str(model.probe),
        model_sha256=model.digest,
        result_key=topo.dfnd.dfn.parameters['result_key'],
        strict_feature_types=sorted(f.feature_type for f in topo.values()),
        strict_parent=parent.feature_id,
        mouth=mouth,
        same_parent=True,
        strips=observations,
    )


def _offset_walls() -> dict:
    """Isolate paired-ray support in a declared observation box."""
    domain = Box(point((-2, -1, -1)), point((2, 1, 1)))
    a, b = point((-2, 0, 0)), point((2, 0, 0))
    side = point((0, 1, 0))
    results = {}
    for name, shift in (('aligned', F(0)), ('staggered', F(3, 2))):
        left = [point((x, -F(4, 5), 0)) for x in (F(-1), F(-1, 2))]
        right = [point((x + shift, F(4, 5), 0)) for x in (F(-1), F(-1, 2))]
        model = Model.from_spheres(
            [*left, *right], [RADIUS] * 4, PROBES[0], domain=domain
        )
        lo, hi = paired_spans(model, a, b, side)
        results[name] = [
            str(4 * sum((v - u for u, v in bounds), F(0))) for bounds in (lo, hi)
        ]
    return results


def study() -> dict:
    """Evaluate the fixed controls with the provisional rule and strict geometry."""
    models = {}
    for name in CASES:
        model, bank, strips = fixture(name)
        network = build_network(model)
        models[name] = [
            _observe(network, replace(model, probe=r), bank, strips) for r in PROBES
        ]
    return dict(
        schema='topomt.benchlab.wet-morphology-controls/1',
        models=models,
        controlled_paired_lengths_nm=_offset_walls(),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
