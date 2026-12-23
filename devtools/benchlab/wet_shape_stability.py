"""Track admitted wet-shape runs against the same geometry across sampled settings."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, pairwise, product
from pathlib import Path

from devtools.benchlab import curved_depressions as bends
from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.bent_course_recovery import _delta2, _path_parameters, _receive
from devtools.benchlab.catalog_topology import STUDIES, _check_public
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_wet_shape import _measure_spans, _supported_runs
from devtools.benchlab.mouth_frame import _rectangular_face
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.shallow_section_routes import _section
from devtools.benchlab.wall_extent import _gaps, _intersect, _union
from devtools.benchlab.well_collar import build_network
from devtools.benchlab.wet_support_selection import _atlas, _record_route
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import contains
from topomt.dfnd import DFNDQuery
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.probe_regions import cross, dot, sub

BASE = F(0.14)
NEAR = BASE / 2
CASES = (*controls.CASES, 'shallow', 'deep')
LABELS = ('groove_candidate', 'cleft_candidate')
ROOT = STUDIES / 'wet_morphology_controls'
ROUTES = ROOT / 'support_selection_v1.json.gz'
SHAPES = ROOT / 'local_shape_v1.json.gz'
SETTINGS = {
    'baseline': (BASE, NEAR),
    'r13': (F(0.13), NEAR),
    'r15': (F(0.15), NEAR),
    'd14': (BASE, BASE),
    'd28': (BASE, 2 * BASE),
}
PANELS = {
    'radii': ('baseline', 'r13', 'r15'),
    'depths': ('baseline', 'd14', 'd28'),
    'all': tuple(SETTINGS),
}
Pair = tuple[F, F]
Footprint = tuple[list[Pair], list[Pair]]
Corner = tuple[int, int, int]


def stable_footprint(observations: list[dict[str, Footprint]], label: str) -> Footprint:
    """Intersect certain support and remove all possibly competing locations."""
    if not observations:
        raise ValueError('The footprint needs at least one sampled setting')
    bounds = [entry.get(label, ([], [])) for entry in observations]
    common = bounds[0][0]
    for lower, _ in bounds[1:]:
        common = _intersect(common, lower)
    competitors = [
        span
        for entry in observations
        for other, (_, upper) in entry.items()
        if other != label
        for span in upper
    ]
    core = _intersect(common, _gaps(competitors, F(1)))
    return core, _union(span for _, upper in bounds for span in upper)


def _read(path: Path) -> dict:
    with gzip.open(path, 'rt') as handle:
        return json.load(handle)


def _reference(case: str) -> tuple[Model, list[Pair]]:
    if case not in controls.CASES:
        return bends.fixture(case), [(p[0], p[1]) for p in bends.COURSE]
    model, _, strips = controls.fixture(case)
    return model, [(strips[0][0][0], F(0)), (strips[-1][0][1], F(0))]


@lru_cache(maxsize=256)
def _sealed_corners(corners: tuple[Corner, ...]) -> bool:
    """Check that each hull facet can be covered by balls at the cube corners."""
    center = (F(1, 2),) * 3
    face_count = 0
    for a, b, c in combinations(corners, 3):
        normal = cross(sub(b, a), sub(c, a))
        if not any(normal):
            continue
        sides = [dot(normal, sub(p, a)) for p in corners]
        lower, upper = min(sides), max(sides)
        if lower < 0 < upper:
            continue
        middle = dot(normal, sub(center, a))
        if (middle <= 0 and lower == 0) or (middle >= 0 and upper == 0):
            return False
        # Unit-cube triangles with no body diagonal are right or
        # equilateral. Their largest circumradius is sqrt(2/3).
        if any(dot(v := sub(p, q), v) > 2 for p, q in combinations((a, b, c), 2)):
            return False
        face_count += 1
    return face_count >= 4


def _interstitial_voids(model: Model, lookup, components: set[int]) -> dict:
    pitch = bends.PITCH
    sites = {a.center for a in model.atoms}
    (radius,) = {a.radius for a in model.atoms}
    expanded2 = (radius + model.probe) ** 2
    if not 2 * pitch**2 / 3 <= expanded2 < 3 * pitch**2 / 4 or any(
        x % pitch for p in sites for x in p
    ):
        raise ArithmeticError(
            'The interstitial-void proof requires its lattice and radius band'
        )
    evidence = {}
    for x, y, z in product(*(range(axis.start, axis.stop - 1) for axis in bends.AXES)):
        corners = tuple(
            (i, j, k)
            for i, j, k in product((0, 1), repeat=3)
            if ((x + i) * pitch, (y + j) * pitch, (z + k) * pitch) in sites
        )
        if not _sealed_corners(corners):
            continue
        xyz = point([(v + F(1, 2)) * pitch for v in (x, y, z)])
        result = lookup.locate(xyz)
        cid = result['component_id']
        if result['access'] != 'enclosed' or cid not in components or cid in evidence:
            raise ArithmeticError(
                'DFND disagrees with the independent interstitial void'
            )
        evidence[cid] = dict(center_nm=list(map(str, xyz)), corners=len(corners))
    if set(evidence) != components:
        raise ArithmeticError(
            'An additional enclosed component lacks an interstitial certificate'
        )
    complete = sum(row['corners'] == 8 for row in evidence.values())
    return dict(
        certified=len(evidence),
        complete_cubes=complete,
        clipped_cubes=len(evidence) - complete,
        centers=evidence,
    )


def _capture(network, model: Model, depth: F, case: str) -> dict:
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=float(model.probe),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        min_size=0,
        workers=1,
        backend='python',
    )
    topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    graph = data.dfn.region_graph
    (component,) = [c for c in graph['components'] if c['opening_ids']]
    enclosed = {c['id'] for c in graph['components'] if not c['opening_ids']}
    families = {'pocket': 1, 'mouth': 1}
    if enclosed:
        families['void'] = len(enclosed)
    if _check_public(topo, graph) != families:
        raise ArithmeticError(f'{case} does not have the expected open parent')
    (oid,) = component['opening_ids']
    frame = _rectangular_face(model, graph, graph['openings'][oid - 1]['patch_ids'])
    if frame is None:
        raise ValueError('The stability panel needs its original planar carrier')
    corners, _, inward = frame
    atlas = _atlas(model)
    proof = None
    if enclosed:
        if case not in ('shallow', 'deep'):
            raise ArithmeticError(f'{case} has unexpected enclosed components')
        proof = _interstitial_voids(model, _AnchorLookup(data, graph, atlas), enclosed)
    path, pieces, vertices = _section(atlas, corners, inward, depth)
    (parent,) = [p.feature_id for p in topo.values() if p.feature_type == 'pocket']
    mouth = topo.get_feature_depth_profile(parent)['openings'][oid]['mouth_id']
    evidence = _record_route(topo, parent, path) if path else dict(status='unresolved')
    return dict(
        result_key=data.dfn.parameters['result_key'],
        parent=parent,
        mouth=mouth,
        pieces=pieces,
        vertices=vertices,
        interstitial_voids=proof,
        **evidence,
    )


def _edges(spans: list[dict], runs: list[dict]) -> dict[str, list[tuple[Pair, Pair]]]:
    start = {tuple(s['start_nm']): i for i, s in enumerate(spans)}
    stop = {tuple(s['stop_nm']): i + 1 for i, s in enumerate(spans)}
    selected: dict[str, list[tuple[Pair, Pair]]] = {label: [] for label in LABELS}
    for run in runs:
        for s in spans[start[tuple(run['start_nm'])] : stop[tuple(run['stop_nm'])]]:
            x0, y0, _ = map(F, s['start_nm'])
            x1, y1, _ = map(F, s['stop_nm'])
            selected[run['shape']].append(((x0, y0), (x1, y1)))
    return selected


def _project(a: Pair, b: Pair, edges: list[tuple[Pair, Pair]]) -> Footprint:
    axis = _delta2(b, a)
    inner, outer = [], []
    for first, last in edges:
        lo, hi = _path_parameters(a, axis, first, last, BASE)
        inner.extend(lo)
        outer.extend(hi)
    return _union(inner), _union(outer)


def _span_strings(bounds: list[Pair]) -> list[list[str]]:
    return [[str(lo), str(hi)] for lo, hi in bounds]


def _compare(
    projections: dict[str, list[dict[str, Footprint]]],
    reference: list[Pair],
    selected: tuple[str, ...],
) -> dict:
    totals: dict[str, dict] = {}
    leg_lengths = []
    for a, b in pairwise(reference):
        x, y = _delta2(b, a)
        length_bound = _sqrt(x * x + y * y, 64)
        if length_bound.lower != length_bound.upper:
            raise ValueError('The reference course needs exact rational leg lengths')
        leg_lengths.append(length_bound.lower)
    for label in LABELS:
        certain = possible = F(0)
        legs = []
        for j, length in enumerate(leg_lengths):
            core, upper = stable_footprint([projections[k][j] for k in selected], label)
            certain += length * sum((b - a for a, b in core), F(0))
            possible += length * sum((b - a for a, b in upper), F(0))
            legs.append(
                dict(common=_span_strings(core), observed_upper=_span_strings(upper))
            )
        total = sum(leg_lengths, F(0))
        totals[label] = dict(
            common_fraction=str(certain / total),
            observed_upper_fraction=str(possible / total),
            legs=legs,
        )
    return dict(settings=list(selected), shapes=totals)


def _case(case: str, archive: dict, prior: dict) -> dict:
    source, reference = _reference(case)
    if archive['model_sha256'] != source.digest:
        raise ArithmeticError('The archived frame identifies a different model')
    network = build_network(source)
    settings = {}
    projections = {}
    for name, (probe, depth) in SETTINGS.items():
        model = replace(source, probe=probe)
        if name in ('baseline', 'd28'):
            layer = archive['layers'][0 if name == 'baseline' else 1]
            picked = {
                **{k: archive[k] for k in ('result_key', 'parent', 'mouth')},
                **{
                    k: layer[k]
                    for k in ('path_nm', 'status', 'source_atoms')
                    if k in layer
                },
            }
        else:
            picked = _capture(network, model, depth, case)
        path = [point(list(map(F, p))) for p in picked.get('path_nm', ())]
        spans = _measure_spans(model, path, BASE)
        runs = _supported_runs(spans)
        if name == 'baseline' and (
            runs != prior['accepted_runs'] or spans != prior['spans']
        ):
            raise ArithmeticError(
                'The selected baseline disagrees with the original shape capture'
            )
        edges = _edges(spans, runs)
        projections[name] = [
            {label: _project(a, b, seq) for label, seq in edges.items()}
            for a, b in pairwise(reference)
        ]
        settings[name] = dict(
            probe_nm=str(probe),
            depth_nm=str(depth),
            **picked,
            measured_spans=len(spans),
            runs=runs,
        )
    return dict(
        case=case,
        reference_nm=[list(map(str, p)) for p in reference],
        settings=settings,
        comparisons={
            key: _compare(projections, reference, panel)
            for key, panel in PANELS.items()
        },
    )


def study(cases: tuple[str, ...]) -> dict:
    """Compare fixed-depth radius changes and fixed-radius section changes."""
    saved = {row['system']: row for row in _read(ROUTES)['planar']}
    prior = {row['case']: row for row in _read(SHAPES)['shape']}
    return dict(
        schema='topomt.benchlab.wet-shape-stability/1',
        route_archive_sha256=sha256(ROUTES.read_bytes()).hexdigest(),
        shape_archive_sha256=sha256(SHAPES.read_bytes()).hexdigest(),
        geometry_tolerance_nm=str(BASE),
        max_measurement_span_nm=str(BASE),
        cases=[_case(case, saved[case], prior[case]) for case in cases],
    )


def _transfer(case: str, capture: dict) -> dict:
    model, reference = _reference(case)
    if capture['model_sha256'] != model.digest:
        raise ArithmeticError('The archived course identifies a different model')
    seed = [point(list(map(F, p))) for p in capture['layers'][0]['path_nm']]
    target = [point((x, y, z - (2 * BASE - NEAR))) for x, y, z in seed]
    records = []
    clear = []
    for (a, b), (c, d) in zip(pairwise(seed), pairwise(target), strict=True):
        contained = all(contains(model.domain, p) for p in (a, b, c, d))
        margin = min(
            controls.rectangle_distance_squared(atom.center, a, b, c)
            - (atom.radius + model.probe) ** 2
            for atom in model.atoms
        )
        if contained and margin > 0:
            clear.append(((a[0], a[1]), (b[0], b[1])))
        records.append(dict(contained=contained, squared_margin_nm2=str(margin)))
    route = None
    if records and len(clear) == len(records):
        topo, _, _, _, _ = _receive(build_network(model), model)
        if topo.dfnd.dfn.parameters['result_key'] != capture['result_key']:
            raise ArithmeticError('The replay lost the original public query identity')
        route = _record_route(topo, capture['parent'], target)
    return dict(
        case=case,
        result_key=capture['result_key'],
        parent=capture['parent'],
        source_depth_nm=str(NEAR),
        target_depth_nm=str(2 * BASE),
        probe_nm=str(BASE),
        edges=records,
        projected_leg_coverage=[
            [_span_strings(part) for part in _project(a, b, clear)]
            for a, b in pairwise(reference)
        ],
        public_route=route,
    )


def transfer_study(cases: tuple[str, ...]) -> dict:
    """Check whether the earlier course can be continued to the deeper plane."""
    saved = {row['system']: row for row in _read(ROUTES)['planar']}
    return dict(
        schema='topomt.benchlab.wet-shape-section-transfer/1',
        route_archive_sha256=sha256(ROUTES.read_bytes()).hexdigest(),
        cases=[_transfer(case, saved[case]) for case in cases],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--case', choices=CASES, action='append')
    parser.add_argument(
        '--transfer', action='store_true', help='check the swept section transfer'
    )
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    run = transfer_study if args.transfer else study
    _write(args.output, run(tuple(args.case) if args.case else CASES))
