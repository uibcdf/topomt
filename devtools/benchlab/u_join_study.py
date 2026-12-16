"""Recover the open U connection before comparing to known section heights."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab import u_section_reference as ref
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.corridor_path import _opening, _points
from devtools.benchlab.face_join import FaceJoin, top_anchors
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.benchlab.shape_study import locate
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify.geometry import contains, segment_is_free
from topomt._ackredit import attributed
from topomt.dfnd.api import _topography_from_dfnd_result

PLAN = 'b289d9666769f54c0876bc09fefcff53c871dec847ca4258443acb916a67f187'
WIDTH = F(1, 10**9)
ENDS = {'connected': True, 'separate': False}


def _read_points(row):
    return tuple(point([F(x) for x in p]) for p in row['anchors_nm'])


def certify(model: Model, anchors: tuple, search: dict) -> dict:
    """Reconstruct both restricted domains and locate both anchors independently."""
    bounds = bounding_box(model)
    if not all(contains(model.domain, p) for p in bounds.vertices):
        raise ValueError('The independent box replay requires a rectangular hull')
    results = {}
    for key, expected in ENDS.items():
        floor = F(search[key + '_nm'])
        lower = point([*bounds.lower[:2], floor])
        # Keep every obstacle. Only the region available to the center shrinks.
        clipped = replace(model, domain=Box(lower, bounds.upper))
        receipt = _measure(clipped, {'a': anchors[0], 'b': anchors[1]})
        locations = receipt['locations']
        if not all(v['free'] and v['region'] is not None for v in locations.values()):
            raise ArithmeticError('Anchor lost from the checked slab')
        if (locations['a']['region'] == locations['b']['region']) != expected:
            raise ArithmeticError(f'Independent slab disagrees at {key} floor')
        results[key] = receipt
    return results


@attributed('dfnd', route='benchlab')
def estimate(model: Model) -> dict:
    """Select top anchors and estimate the join using only the current geometry.

    Parameters
    ----------
    model
        Steric model with rectangular upper face and the fixed probe, in nm.

    Returns
    -------
    dict
        Original mouth inventory, chosen openings, spatial controls and
        the complete bracket history.

    Raises
    ------
    ValueError
        Anchors cannot be matched to distinct openings on one component.
    ArithmeticError
        A shortcut contradicts the spatial partition or the path geometry.
    """
    network, raw = native_result(model, backend='python')
    topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    graph = data.dfn.region_graph
    _check_public(topo, graph)
    anchors = top_anchors(model)
    positions = [locate(data, p) for p in anchors]
    selected = [_opening(graph, pos) for pos in positions]
    if (
        None in selected
        or len(set(selected)) != 2
        or len({p['component_id'] for p in positions}) != 1
    ):
        raise ValueError('Expected two distinct openings on one finite component')
    solver = FaceJoin(model, *anchors)
    search = solver.search(WIDTH)
    floors = {k: F(search[k + '_nm']) for k in ENDS}
    spatial = {k: solver.spatial(h) for k, h in floors.items()}
    if spatial != ENDS:
        raise ArithmeticError('Search contradicts the spatial partition')
    path = []
    if solver.path.clear(floors['connected']):
        path = solver.path.points(floors['connected'])
        if not all(segment_is_free(model, a, b) for a, b in pairwise(path)):
            raise ArithmeticError('Projected path intersects an expanded site')
    # The registered family and child labels only enter the report.
    (parent,) = (p for p in topo.values() if p.feature_type != 'mouth')
    profile = topo.get_feature_depth_profile(parent.feature_id)
    mouths = {str(i): r['mouth_id'] for i, r in profile['openings'].items()}
    if profile['component_id'] != positions[0]['component_id'] or not all(
        mouths.get(str(i)) for i in selected
    ):
        raise ValueError('Unmatched top openings in the public result')
    return dict(
        model=model.digest,
        probe_nm=str(model.probe),
        result_key=profile['result_key'],
        component_key=profile['component_key'],
        parent=parent.feature_id,
        family=parent.feature_type,
        mouths=mouths,
        selected=selected,
        anchors_nm=_points(anchors),
        path_nm=_points(path),
        search=search,
        spatial=spatial,
    )


def study() -> dict:
    """Compare only after both estimates have been fixed and independently checked."""
    if sha256((ref.CASE / 'join_protocol.md').read_bytes()).hexdigest() != PLAN:
        raise ValueError('Changed first-connection protocol')
    models = {k: ref.model(k) for k in ref.CASES}
    cases = {k: estimate(m) for k, m in models.items()}
    for name, row in cases.items():
        if row['search']['status'] != 'resolved':
            raise ArithmeticError('Requested join width remains unresolved')
        row['reference'] = certify(models[name], _read_points(row), row['search'])
    for name, row in cases.items():
        split = ref.thresholds(models[name])['split']
        search = row['search']
        if (
            not F(search['connected_nm'])
            <= F(split[0])
            <= F(split[1])
            <= F(search['separate_nm'])
        ):
            raise ArithmeticError(
                'Slab transition differs from the predicted horizontal split'
            )
        row['horizontal_split_nm'] = split
    return dict(
        schema='topomt.benchlab.u-join/1',
        protocol_sha256=PLAN,
        reference_sha256=ref.RECEIPT,
        backend='python',
        width_nm=str(WIDTH),
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    output = parser.parse_args().output
    if output.exists():
        parser.error('Choose a new output path')
    _write(output, study())
