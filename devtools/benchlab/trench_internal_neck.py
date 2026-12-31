"""Test a recess whose neck is parallel to no face of the convex hull."""

import argparse
from collections import Counter
from collections.abc import Iterable
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

from devtools.benchlab import lateral_reference as lateral
from devtools.benchlab import trench_recess
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.static_morphology_closeout import LINEAGE
from devtools.benchlab.trench_irregular_transfer import (
    PITCH,
    RADII,
    SCALE,
    Plane,
    Point,
    _enclosure_samples,
    _measure_extent,
    _opening_frame,
    _parent_capture,
    _point,
    _qualify_candidates,
    candidate_planes,
    transform,
)
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt.dfnd.core.probe_regions import cross, dot, sub
from topomt.dfnd.core.section_partition import integer_plane

PROTOCOL = '60399df5f3c31f735d572be2d2c17177bd81fe2590ac7e6917485a5462f42518'
SHEAR = F(1, 256)
SECTION_BUDGET = 16


def mesh_planes(
    centers: list[Point],
    faces: Iterable[tuple[int, ...]],
    open_points: list[Point],
    enclosed_points: list[Point],
    mouth_normal: Point,
) -> dict[Plane, int]:
    """Count distinct triangles on tangential planes separating the witnesses."""
    supports: Counter[Plane] = Counter()
    for i, j, k in {tuple(sorted(face)) for face in faces}:
        a, b, c = centers[i], centers[j], centers[k]
        normal = cross(sub(b, a), sub(c, a))
        if not any(normal) or dot(normal, mouth_normal) != 0:
            continue
        primitive, _ = integer_plane(normal, F(0))
        sign = 1 if next(v for v in primitive if v) > 0 else -1
        direction = point([sign * v for v in primitive])
        supports[direction, dot(direction, a)] += 1

    projection = {}
    result = {}
    for (normal, level), count in sorted(supports.items()):
        if normal not in projection:
            exterior = [dot(normal, p) for p in open_points]
            interior = [dot(normal, p) for p in enclosed_points]
            projection[normal] = (
                min(exterior),
                max(exterior),
                min(interior),
                max(interior),
            )
        lo_open, hi_open, lo_closed, hi_closed = projection[normal]
        if hi_open < level < lo_closed:
            result[normal, level] = count
        elif hi_closed < level < lo_open:
            result[point([-v for v in normal]), -level] = count
    return dict(sorted(result.items()))


def tilted_model() -> tuple[Model, Model]:
    """Move the outer y walls and apply an exact oblique similarity."""
    original = trench_recess.fixture('lateral', RADII[0])
    domain = original.domain
    assert isinstance(domain, Box)
    walls = (domain.lower[1], domain.upper[1])

    def receive(center: Point) -> Point:
        x, y, z = center
        return transform(point((x, y + SHEAR * z if y in walls else y, z)))

    atoms = tuple(
        replace(a, center=receive(a.center), radius=SCALE * a.radius)
        for a in original.atoms
    )
    bounds = Box(
        point([min(a.center[i] for a in atoms) for i in range(3)]),
        point([max(a.center[i] for a in atoms) for i in range(3)]),
    )
    model = replace(
        original,
        atoms=atoms,
        domain=bounds,
        probe=SCALE * original.probe,
        source_sha256=PROTOCOL,
    ).with_center_hull()
    if set(model.domain.vertices) != {receive(p) for p in domain.vertices}:
        raise ArithmeticError('The tilting did not preserve the intended hull')
    return original, model


def _reference(original, model):
    lateral.check_neck(original)
    points = lateral.positions()
    neck = points['neck'][1]
    domain = original.domain
    grids = [
        sorted({a.center[i] for a in original.atoms if a.center[1] >= neck})
        for i in range(3)
    ]
    sites = {a.center for a in original.atoms}
    for i, values in enumerate(grids):
        if any(b - a != PITCH for a, b in pairwise(values)):
            raise ArithmeticError(
                'The independent covering bound requires a regular grid'
            )
        for side in values[-1:] if i == 1 else (values[0], values[-1]):
            face = [coords if j != i else [side] for j, coords in enumerate(grids)]
            if not set(product(*face)) <= sites:
                raise ArithmeticError('The reference distal wall is incomplete')
    expanded = original.atoms[0].radius + RADII[-1]
    displacement = SHEAR * (domain.upper[2] - domain.lower[2])
    if (
        min(neck - domain.lower[1], domain.upper[1] - neck) - displacement <= expanded
        or lateral.area(RADII[-1], 'neck').upper != 0
        or (PITCH / 2) ** 2 + ((PITCH + displacement + SHEAR * PITCH) / 2) ** 2
        >= expanded**2
    ):
        raise ArithmeticError(
            'The shifted outer walls invalidate the enclosure reference'
        )
    route = list(map(transform, trench_recess.approaches('lateral')[0]))
    high = replace(model, probe=SCALE * RADII[-1])
    middle = points['middle']
    roof = point((*middle[:2], domain.upper[2]))
    if (
        not all(segment_is_free(model, a, b) for a, b in pairwise(route))
        or not point_is_free(high, transform(points['recess']))
        or not segment_is_free(high, transform(middle), transform(roof))
    ):
        raise ArithmeticError('The independent approach, fit or direct escape failed')
    trace = _read(
        lateral.CASE / 'lateral_radius_lineage_v1.json.gz', LINEAGE['lateral']
    )
    hull_change = (
        (domain.upper[0] - domain.lower[0])
        * (domain.upper[2] - domain.lower[2])
        * displacement
        / 2
    )
    site_displacement = sum(
        abs(SHEAR * a.center[2])
        for a in original.atoms
        if a.center[1] == domain.upper[1]
    )
    bounds = []
    for radius, record in (
        (RADII[0], trace['levels'][0]['geometry']['rooms']['recess']['volume_nm3']),
        (RADII[-1], trace['levels'][-1]['geometry']['recess']['volume_nm3']),
    ):
        allowance = (
            hull_change
            + 4 * (original.atoms[0].radius + radius) ** 2 * site_displacement
        )
        lo, hi = map(F, record)
        bounds.append((SCALE**3 * (lo - allowance), SCALE**3 * (hi + allowance)))
    normal = point((-4, 3, 0))
    if any(not any(cross(normal, point(row[:3]))) for row in domain_planes(model)):
        raise ArithmeticError('An outer hull face is parallel to the reference neck')
    return (normal, dot(normal, transform(points['neck']))), bounds


def study() -> dict:
    """Compare two candidate generators against the same exact section checks."""
    original, model = tilted_model()
    topo, raw, graph, opening, parent = _parent_capture(model)
    state, registry = _state(topo, raw), topo.to_records()
    larger, probe, samples, closed, open_points, enclosed_points = _enclosure_samples(
        topo, parent
    )
    record = dict(
        case='internal_neck',
        model_sha256=model.digest,
        state=state,
        parent=parent.feature_id,
        original_mouth=opening['id'],
        samples=samples,
    )
    if len(closed) != 1 or not open_points:
        return dict(record, status='unsupported_descendants')
    (room,) = closed
    mouth, directions = _opening_frame(model, graph, opening)
    network = topo.dfnd.network
    by_source = {a.source_id: a.center for a in model.atoms}
    centers = [by_source[int(i)] for i in network.atom_indices_map]
    faces = (
        tuple(map(int, row))
        for row in network.face_atom_keys_per_tet_face.reshape(-1, 3)
    )
    supported = mesh_planes(centers, faces, open_points, enclosed_points, mouth)
    routes = {
        'hull': candidate_planes(centers, open_points, enclosed_points, directions),
        'mesh': list(supported),
    }
    extents = {}
    trials = {}
    for name, candidates in routes.items():
        if len(candidates) > SECTION_BUDGET:
            trials[name] = dict(status='section_budget', proposed=len(candidates))
            continue
        rows = (
            _qualify_candidates(model, network, probe, candidates) if candidates else []
        )
        for plane, row in zip(candidates, rows, strict=True):
            if name == 'mesh':
                row['supporting_triangles'] = supported[plane]
        selected = [r for r in rows if r['status'] == 'candidate']
        trials[name] = dict(status='unresolved_cut', candidates=rows)
        if len(selected) == 1:
            (plane,) = selected
            extent = _measure_extent(topo, parent, opening, larger, room, plane)
            trials[name].update(status='unresolved_base_extent')
            if extent is not None:
                extents[name] = plane, extent
    # The withheld plane and intervals cannot influence proposal generation.
    reference, bounds = _reference(original, model)
    for name, (plane, (initial, final, child)) in extents.items():
        trials[name].update(
            status='measured',
            selected=plane,
            descendant=child,
            reference_plane_matches=(
                (_point(plane['normal']), F(plane['offset_nm'])) == reference
            ),
            reference_volumes_include_measurements=probe == SCALE * RADII[-1]
            and all(
                lo <= x <= y <= hi
                for (x, y), (lo, hi) in zip((initial, final), bounds, strict=True)
            ),
            base_nm3=list(map(str, initial)),
            enclosed_nm3=list(map(str, final)),
        )
    if state != _state(topo, raw) or registry != topo.to_records():
        raise ArithmeticError('The inference changed the original capture')
    return dict(
        record,
        status='compared',
        routes=trials,
        witness_counts=[len(open_points), len(enclosed_points)],
        reference_plane=[list(map(str, reference[0])), str(reference[1])],
        reference_bounds_nm3=[list(map(str, interval)) for interval in bounds],
    )


def main() -> None:
    """Write a new receipt for the frozen tilted-hull control."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a fresh destination')
    protocol = (
        Path(__file__).resolve().parents[2]
        / 'devguide/DFND/trench_internal_neck_protocol.md'
    )
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The reserved internal-neck protocol changed')
    _write(
        args.output,
        dict(
            study(),
            schema='topomt.benchlab.trench-internal-neck/1',
            protocol_sha256=PROTOCOL,
        ),
    )


if __name__ == '__main__':
    main()
