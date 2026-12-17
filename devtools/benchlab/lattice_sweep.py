"""Compare joint slab transitions on a cubic lattice with a one-axis control."""

import argparse
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise, product
from pathlib import Path

from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.check_shared_faces import check_witness_partitions
from devtools.benchlab.corridor_path import _opening, _points
from devtools.benchlab.face_sweep import FaceSweep
from devtools.benchlab.four_window_chamber_reference import (
    _measure,
    _measure_with_context,
)
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.benchlab.shape_study import locate
from devtools.benchlab.simple_cubic_lattice import CASE, INPUT, D, _side, model_at
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify.geometry import contains, segment_is_free
from topomt._ackredit import attributed
from topomt.dfnd.api import _topography_from_dfnd_result

PLAN = '6766cf4842e33f8bd5741c6cab41686755c4bb6562540dd181f6785596ce9f41'
WIDTHS = {'coarse': F(1, 64), 'fine': F(1, 10**9)}
SCALE = F(63, 64)


def compressed() -> Model:
    """Reduce the x spacing of the third lattice model, keeping its radii."""
    model = model_at(3)
    centers = [(a.center[0] * SCALE, *a.center[1:]) for a in model.atoms]
    dx = D * SCALE
    return Model.from_spheres(
        centers,
        [a.radius for a in model.atoms],
        model.probe,
        domain=Box(point([-dx, -D, -D]), point([dx, D, D])),
    ).with_center_hull()


def _stations(solver):
    return {str(i): p for i, p in enumerate(solver.anchors)}


def certify(solver: FaceSweep, sample: dict) -> dict:
    """Independently check the entire partition in a positive-thickness box."""
    model = solver.model
    bounds = bounding_box(model)
    if not all(contains(model.domain, p) for p in bounds.vertices):
        raise ValueError('Expected a rectangular lattice hull')
    floor = solver.top - F(sample['depth_nm'])
    if not bounds.lower[2] <= floor < solver.top:
        raise ValueError('Expected a positive slab depth')
    clipped = replace(
        model, domain=Box(point([*bounds.lower[:2], floor]), bounds.upper)
    )
    receipt = _measure(clipped, _stations(solver))
    groups = defaultdict(list)
    for key, loc in receipt['locations'].items():
        if not loc['free'] or loc['region'] is None:
            raise ArithmeticError('Missing anchor in the checked slab')
        groups[loc['region']].append(int(key))
    if sorted(sorted(g) for g in groups.values()) != sample['groups']:
        raise ArithmeticError('Independent slab partition differs')
    # Check the actual routes as well as their transitive closure.
    for pair, path in solver.paths.items():
        clear = all(
            segment_is_free(clipped, a, b) for a, b in pairwise(path.points(floor))
        )
        if clear != (list(pair) in sample['paths']):
            raise ArithmeticError('Projected route differs from the all-atom check')
    return receipt


@attributed('dfnd', route='benchlab')
def original(solver: FaceSweep) -> dict:
    """Trace the top pieces in the original uncut DFND and public result."""
    model = solver.model
    ref, checked = _measure_with_context(model, _stations(solver))
    network, raw = native_result(model, backend='python')
    topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    graph = data.dfn.region_graph
    witnesses = check_witness_partitions(graph, checked)
    public = _check_public(topo, graph)
    top = set(_side(graph, model, 2, solver.top))
    # Anchor lookup uses the graph's numeric ID, exposed by the depth profile.
    profiles = {}
    for feature in topo.values():
        if feature.feature_type != 'mouth':
            profile = topo.get_feature_depth_profile(feature.feature_id)
            profiles[profile['component_id']] = profile
    selected = []
    used: set[int] = set()
    for key, anchor in _stations(solver).items():
        pos = locate(data, anchor)
        opening = _opening(graph, pos)
        profile = profiles[pos['component_id']]
        row = profile['openings'][opening]
        patches = top.intersection(row['patch_ids'])
        if not patches.intersection(pos['patch_ids']) or used.intersection(patches):
            raise ArithmeticError('Ambiguous top patch ownership')
        used.update(patches)
        # Reference IDs are local. Match via the same physical points.
        p = graph['patches'][min(patches)]['witness_nm']
        loc = checked.query_anchors(anchors={'p': point(list(map(F, p)))}, pairs=[])[
            'locations'
        ]['p']
        found = ref['locations'][key]
        if (
            found['opening'] is None
            or found['opening'] != loc['boundary_patch_id']
            or found['region'] != loc['region_id']
        ):
            raise ArithmeticError('Original opening identity differs')
        selected.append(
            dict(
                opening=opening,
                patches=sorted(patches),
                parent=profile['feature_id'],
                component_id=profile['component_id'],
                component_key=profile['component_key'],
                mouth_id=row['mouth_id'],
            )
        )
    if used != top or len({p['opening'] for p in ref['locations'].values()}) != len(
        selected
    ):
        raise ArithmeticError('Incomplete lattice top partition')
    return dict(
        public=dict(public),
        selected=selected,
        reference=ref,
        witnesses=witnesses,
        result_key=data.dfn.parameters['result_key'],
    )


def estimate(solver: FaceSweep) -> dict:
    """Search at both widths without consulting the analytic thresholds."""
    return {name: solver.search(width) for name, width in WIDTHS.items()}


def check_predictions(solver: FaceSweep, results: dict) -> dict:
    """Test the six analytic pair thresholds after the geometric searches."""
    model = solver.model
    n = {1: 1, 2: 4, 3: 4, 4: 0, 5: 0}[model.probe * 16]
    if len(solver.anchors) != n:
        raise ArithmeticError('Wrong number of free top pieces')
    x, y, z = bounding_box(model).upper
    bx, by = x / 2, y / 2
    if n == 4 and solver.anchors != tuple(product((-bx, bx), (-by, by), (z,))):
        raise ArithmeticError('The selected anchors differ from the square centers')
    r2 = (model.probe + F(1, 8)) ** 2
    hx2, hy2 = r2 - by**2, r2 - bx**2
    expected = {}
    for i, j in combinations(range(n), 2):
        a, b = solver.anchors[i], solver.anchors[j]
        expected[i, j] = max(hx2 if a[0] != b[0] else 0, hy2 if a[1] != b[1] else 0)
    for name, result in results.items():
        if result['status'] != 'resolved' or result['disconnected']:
            raise ArithmeticError('Unresolved lattice search')
        pending = expected.copy()
        for event in result['events']:
            lo, hi = F(event['separate_nm']), F(event['connected_nm'])
            for i, j in event['pairs']:
                depth2 = pending.pop((i, j), None)
                if (
                    depth2 is None
                    or not lo**2 <= depth2 < hi**2
                    or hi - lo > WIDTHS[name]
                ):
                    raise ArithmeticError('Unexpected pair or first connection depth')
        count = len(set(expected.values())) if name == 'fine' else int(bool(expected))
        if pending or len(result['events']) != count:
            raise ArithmeticError('Missing pairs or unexpected number of intervals')
    return dict(x=str(hx2), y=str(hy2)) if n == 4 else {}


def _endpoints(solver, results):
    proofs = {}
    for result in results.values():
        trials = {t['depth_nm']: t for t in result['trials']}
        for event in result['events']:
            for key in ('separate_nm', 'connected_nm'):
                depth = event[key]
                if F(depth) and depth not in proofs:
                    proofs[depth] = certify(solver, trials[depth])
    return proofs


def study() -> dict:
    """Freeze estimates before checking original ownership, slabs and predictions."""
    if sha256((CASE / 'sweep_protocol.md').read_bytes()).hexdigest() != PLAN:
        raise ValueError('Changed sweep protocol')
    solvers = {str(i): FaceSweep(model_at(i)) for i in range(1, 6)}
    solvers['compressed'] = FaceSweep(compressed())
    searches = {key: estimate(solver) for key, solver in solvers.items()}
    cases = {}
    for key, solver in solvers.items():
        results = searches[key]
        cases[key] = dict(
            model=solver.model.digest,
            probe_nm=str(solver.model.probe),
            anchors_nm=_points(solver.anchors),
            original=original(solver),
            search=results,
            slabs=_endpoints(solver, results),
            threshold_squared_nm2=check_predictions(solver, results),
        )
    return dict(
        schema='topomt.benchlab.lattice-sweep/1',
        protocol_sha256=PLAN,
        input_sha256=INPUT,
        backend='python',
        x_scale=str(SCALE),
        widths_nm={k: str(w) for k, w in WIDTHS.items()},
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    output = parser.parse_args().output
    if output.exists():
        parser.error('Choose a fresh output path')
    _write(output, study())
