"""Compare the reference strips and inferred course of a bent trench."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

from devtools.benchlab import local_wet_shape as local
from devtools.benchlab import trench_course_review as review
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.mouth_frame import _rectangular_face
from devtools.benchlab.parent_shape_observations import (
    _bounds_for,
    _bundle,
    _roundtrip,
    _route_record,
    _span_groups,
)
from devtools.benchlab.shallow_section_routes import _section
from devtools.benchlab.terminal_recess import _capture
from devtools.benchlab.wet_morphology_controls import development_shape
from devtools.benchlab.wet_route_and_lineage import _restore, _route_view
from devtools.benchlab.wet_support_selection import _atlas
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw

ROOT = Path(__file__).resolve().parents[2]
PROTOCOL = 'a3b16e3d374e61da204cd648ec997fb78b1914cbea20b381efb28caf60bcee14'
H = F(1, 4)
PROBE = H / 2
TOP = 4 * H
HEIGHT = TOP - PROBE / 2
Point = tuple[F, F, F]


def fixture() -> Model:
    """Build the ordered atomic lattice and the two unequal arms."""
    protocol = ROOT / 'devguide/DFND/bent_trench_width_control.md'
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The held-out lattice protocol changed')
    sites = [
        point((x * H, y * H, z * H))
        for x, y, z in product(range(-9, 4), range(-2, 11), range(5))
        if z == 0 or not ((-9 < x < 3 and abs(y) < 2) or (abs(x) < 3 and -2 < y < 10))
    ]
    atoms = tuple(Atom(i, p, H / 2) for i, p in enumerate(sites))
    return Model(atoms, PROBE, Box(sites[0], sites[-1]), PROTOCOL)


def _strip_paths() -> dict[str, list[Point]]:
    return {
        'horizontal': [point((x * H, 0, HEIGHT)) for x in (F(-15, 2), F(-7, 2))],
        'vertical': [point((0, y * H, HEIGHT)) for y in (F(7, 2), F(17, 2))],
    }


def _elbow(height: F) -> list[Point]:
    return [point((x * H, y * H, height)) for x, y in ((-6, 0), (0, 0), (0, 6))]


def reference(model: Model) -> dict:
    """Check prescribed segments and enclose strip dimensions independently."""
    depth = (3 * H, (4 - _sqrt(F(3, 4), 96).lower) * H)
    strips = {}
    for (name, path), separation, length in zip(
        _strip_paths().items(), (4, 6), (4, 5), strict=True
    ):
        width = ((separation - 2) * H, (separation - _sqrt(F(2), 96).lower) * H)
        strips[name] = dict(
            length_nm=str(length * H),
            path_nm=[list(map(str, p)) for p in path],
            depth_nm=list(map(str, depth)),
            width_nm=list(map(str, width)),
            shape=development_shape(depth, width, length * H > width[1]),
        )
    inset = _elbow(HEIGHT)
    roof = _elbow(TOP)
    exits = ((inset[0], roof[0]), (inset[-1], roof[-1]))
    if not all(
        segment_is_free(model, a, b)
        for a, b in (*exits, *pairwise(roof), *map(tuple, _strip_paths().values()))
    ):
        raise ArithmeticError('A prescribed strip or route to the top face is blocked')
    return dict(
        model_sha256=model.digest,
        paths=dict(
            elbow=all(segment_is_free(model, a, b) for a, b in pairwise(inset)),
            chord=segment_is_free(model, inset[0], inset[-1]),
        ),
        strips=strips,
    )


def _route_checks(topo, path: list[Point]) -> dict:
    a, _, b = path
    first, last = [
        topo.get_probe_access_profile(puw.quantity(p, 'nm'))['samples'][0]
        for p in (a, b)
    ]
    if (
        first['access'] != 'open'
        or last['access'] != 'open'
        or first['feature_id'] is None
        or first['feature_id'] != last['feature_id']
        or first['openings'] is None
        or first['openings'] != last['openings']
        or len(first['openings']) != 1
    ):
        raise ArithmeticError('The two stations must reach the same parent and opening')
    parent = first['feature_id']
    ((opening_id, opening),) = first['openings'].items()
    elbow = _route_view(topo, parent, path)
    blocked = topo.get_feature_route_clearance(parent, puw.quantity([a, b], 'nm'))
    if blocked['status'] != 'unavailable' or blocked['reason'] != 'blocked_route':
        raise ArithmeticError('The public direct route must be blocked')
    return dict(
        parent=parent,
        opening_id=opening_id,
        opening=opening,
        elbow=elbow,
        chord=dict(status=blocked['status'], reason=blocked['reason']),
    )


def _supported_strips(model: Model, expected: dict) -> dict:
    compared = {}
    for name, path in _strip_paths().items():
        spans = local._measure_spans(model, path, model.probe)
        runs = local._supported_runs(spans)
        target = expected['strips'][name]
        for span in spans:
            for measurement in ('depth_nm', 'width_nm'):
                lo, hi = review._bounds(span[measurement])
                ref_lo, ref_hi = review._bounds(target[measurement])
                if lo > ref_hi or hi < ref_lo:
                    raise ArithmeticError('The strip bounds disagree')
        if [row['shape'] for row in runs] != [target['shape']]:
            raise ArithmeticError('The supplied strip lost its local shape')
        compared[name] = dict(spans=spans, runs=runs)
    return compared


def _readback(topo, owner: dict, scales: dict) -> dict:
    routes = {}
    observations = []
    for scale, record in scales.items():
        spans = record['spans']
        for lo, hi, shape in _span_groups(spans, record['runs']):
            key = f'spans-{lo}-{hi}'
            sections = spans[lo:hi]
            points = [sections[0]['start_nm'], *(s['stop_nm'] for s in sections)]
            routes[key] = _route_record([[p[0], p[1], str(HEIGHT)] for p in points])
            observations.append(
                dict(
                    state='admitted' if shape else 'unresolved',
                    shape=shape,
                    window_each_side_in_probe_radii=scale,
                    location=dict(kind='course_span', route=key, span_indices=[lo, hi]),
                    depth_nm=_bounds_for(sections, 'depth_nm'),
                    width_nm=_bounds_for(sections, 'width_nm'),
                    projected_length_nm=str(sum(F(s['length_nm'][0]) for s in sections))
                    if shape
                    else None,
                )
            )
    for name, inset, roof in zip(
        ('horizontal_exit', 'vertical_exit'),
        (_elbow(HEIGHT)[i] for i in (0, -1)),
        (_elbow(TOP)[i] for i in (0, -1)),
        strict=True,
    ):
        routes[name] = _route_record(
            [list(map(str, p)) for p in (inset, roof)], 'to_mouth'
        )
    labels = {row['shape'] for row in observations if row['shape']}
    bundle = _bundle(
        topo,
        dict(parent=owner['parent'], mouth=owner['opening']['mouth_id']),
        owner['opening_id'],
        dict(
            summary='mixed' if len(labels) > 1 else next(iter(labels), 'unresolved'),
            routes=routes,
            observations=observations,
            access=dict(elbow=owner['elbow']['status'], chord=owner['chord']),
            policy=dict(
                section_depth_nm=str(PROBE / 2),
                measurement='secant_normal_width_at_half_depth',
                scope='local_course_observation',
            ),
        ),
    )
    return _roundtrip('bent_trench_width', topo, owner['parent'], bundle)


def study() -> dict:
    """Replay the held-out lattice with the strict Python backend."""
    model = fixture()
    expected = reference(model)
    if expected['paths'] != {'elbow': True, 'chord': False}:
        raise ArithmeticError('The prescribed detour control changed')
    strips = _supported_strips(model, expected)
    topo, raw = _capture(model, 'python')
    path = _elbow(HEIGHT)
    observed = _route_checks(topo, path)
    restored = _restore(topo)
    if (
        _route_checks(restored, path) != observed
        or restored.to_records() != topo.to_records()
    ):
        raise ArithmeticError('Public readback lost the original geometry')
    del restored
    graph = topo.dfnd.dfn.region_graph
    opening = observed['opening']
    frame = _rectangular_face(model, graph, opening['patch_ids'])
    if frame is None or frame[2] != (0, 0, -1):
        raise ValueError('Expected one planar opening on the top face')
    route, pieces, vertices = _section(_atlas(model), frame[0], frame[2], PROBE / 2)
    if not route or not all(segment_is_free(model, a, b) for a, b in pairwise(route)):
        raise ArithmeticError('The inferred route must be available and clear')
    route_report = _route_view(topo, observed['parent'], route)
    spans = local._measure_spans(model, route, model.probe)
    scales = review._scale_replay(model, spans, HEIGHT)
    return dict(
        schema='topomt.benchlab.bent-trench-width/1',
        reference=expected,
        atom_count=len(model.atoms),
        probe_nm=str(model.probe),
        state=_state(topo, raw),
        strips=strips,
        routes=observed,
        original=dict(
            path_nm=[list(map(str, p)) for p in route],
            report=route_report,
            spans=spans,
            runs=local._supported_runs(spans),
            section_pieces=pieces,
            section_vertices=vertices,
        ),
        scales=scales,
        readback=_readback(topo, observed, scales),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
