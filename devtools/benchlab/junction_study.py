"""Infer a junction from the strict DFN, then compare it with held-out routes."""

import json
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab import catalog_topology
from devtools.benchlab.junction_graph import measure_component
from devtools.benchlab.junction_reference import (
    ARTIFACTS,
    BANDS,
    BEND,
    PROTOCOL,
    PROTOCOL_SHA,
    Y,
    input_profile,
    y_separation,
)
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.probe_radius_tree import _opening_id
from devtools.reference_validator.model import decode_point, point
from devtools.reference_validator.verify.geometry import _squared, point_is_free
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._anchor import locate_anchor


def _point_between(a, b, t):
    return point([x + t * (y - x) for x, y in zip(a, b, strict=True)])


def _intersection(a, b, center, half_width):
    lo, hi = F(0), F(1)
    for x, y, c in zip(a, b, center, strict=True):
        delta = y - x
        if delta:
            start, end = sorted(
                ((c - half_width - x) / delta, (c + half_width - x) / delta)
            )
            lo, hi = max(lo, start), min(hi, end)
        elif abs(x - c) > half_width:
            return None
    return (lo, hi) if lo <= hi else None


def _trace(route, center, radius):
    # One unit of parameter runs from each path vertex to its successor.
    intervals = []
    for i, (a, b) in enumerate(zip(route, route[1:])):
        cut = _intersection(a, b, center, radius)
        if cut is not None:
            lo, hi = (i + t for t in cut)
            if intervals and intervals[-1][1] == lo:
                intervals[-1][1] = hi
            else:
                intervals.append([lo, hi])

    def xyz(t):
        i = min(int(t), len(route) - 2)
        return list(map(str, _point_between(route[i], route[i + 1], t - i)))

    return [
        dict(
            parameters=list(map(str, interval)), endpoints_nm=[xyz(t) for t in interval]
        )
        for interval in intervals
    ]


def _locations(data, backend):
    @cache
    def locate(p):
        loc = locate_anchor(data, puw.quantity(list(p), 'nm'), backend=backend)
        return dict(
            point_nm=loc['anchor_nm'],
            fit=loc['fit'],
            access=loc['access'],
            component_id=loc['component_id'],
            region_ids=loc['region_ids'],
            patch_ids=loc['patch_ids'],
            opening_id=_opening_id(loc),
        )

    return locate


def _arm_membership(row, distal, opening):
    for band in row['bands']:
        for cut in (band['inner'], band['outer']):
            candidates = [g for g in cut['groups'] if g['opening_ids'] == [opening]]
            if (
                len(candidates) != 1
                or not distal['region_ids']
                or not set(distal['region_ids']) <= set(candidates[0]['region_ids'])
            ):
                return False
    return True


def _evaluate(case, data, measurements, model, ref, backend):
    locate = _locations(data, backend)
    anchors = ref['anchors'] if case == Y else ref['named_points']
    origin = decode_point(anchors['junction' if case == Y else 'middle']['point'])
    held_out = locate(origin)
    row = next(
        (c for c in measurements if c['component_id'] == held_out['component_id']), None
    )
    if not row or row['center_nm'] is None:
        return dict(
            status='unresolved',
            reason='No distinct terminal candidate in the reference component',
            held_out=held_out,
        )
    center = point(list(map(F, row['center_nm'])))
    center_loc = locate(center)
    graph = data.dfn.region_graph
    xyz = {n['id']: point(list(map(F, n['witness_nm']))) for n in graph['nodes']}
    error2 = _squared(center, origin)
    support_error2 = max(_squared(xyz[i], origin) for i in row['optimal_region_ids'])
    n_arms = 3 if case == Y else 2
    criteria = dict(
        connected_optimum=len(row['optimum_groups']) == 1,
        center_fits=point_is_free(model, center)
        and center_loc['component_id'] == row['component_id'],
        terminal_arms_at_both_bands=all(
            b['terminal_arms'] == n_arms for b in row['bands']
        ),
    )
    names = ('east', 'north', 'west') if case == Y else ('entry', 'exit')
    ends = {name: locate(decode_point(anchors[name]['point'])) for name in names}
    ids = {e['opening_id'] for e in ends.values()}
    criteria['distinct_held_out_terminals'] = (
        None not in ids
        and len(ids) == n_arms
        and ids == set(row['opening_ids'])
        and all(e['component_id'] == row['component_id'] for e in ends.values())
    )
    evidence = {}
    if case == Y:
        criteria['location_within_tolerance'] = (
            error2 <= (F(str(PROTOCOL['location_tolerance_A'])) / 10) ** 2
        )
        criteria['all_tied_witnesses_within_tolerance'] = (
            support_error2 <= (F(str(PROTOCOL['support_tolerance_A'])) / 10) ** 2
        )
        separation = y_separation(center)
        evidence['separation'] = separation
        criteria['physical_separation_at_inferred_center'] = (
            separation['status'] == 'proved'
        )
        arms = {}
        for name in names:
            end = decode_point(anchors[name]['point'])
            distal = locate(_point_between(origin, end, F(9, 10)))
            cuts = {
                str(r): _trace([origin, end], center, r)
                for r in sorted({r for band in BANDS for r in band})
            }
            arms[name] = dict(
                distal=distal,
                cross_sections=cuts,
                matches_distal_arm=_arm_membership(
                    row, distal, ends[name]['opening_id']
                ),
            )
        evidence['arms'] = arms
        criteria['distal_anchors_in_their_own_arms'] = all(
            a['matches_distal_arm'] for a in arms.values()
        )
    else:
        route = [decode_point(p) for p in ref['checked_paths']['bend']['points_nm']]
        cuts = {
            str(r): _trace(route, center, r)
            for r in sorted({v for b in BANDS for v in b})
        }
        evidence['bend_sections'] = cuts
        criteria['bend_crosses_each_cube_twice'] = all(
            len(c) == 1
            and 0 < F(c[0]['parameters'][0]) < F(c[0]['parameters'][1]) < len(route) - 1
            for c in cuts.values()
        )
    return dict(
        status='within_protocol' if all(criteria.values()) else 'outside_protocol',
        criteria=criteria,
        held_out=held_out,
        opening_witnesses=ends,
        center=center_loc,
        center_error_squared_nm2=str(error2),
        max_witness_error_squared_nm2=str(support_error2),
        **evidence,
    )


@attributed('dfnd')
def observe(case: str, *, backend: Literal['python', 'rust'] = 'python') -> dict:
    """Measure finite graph candidates before opening their physical reference.

    Parameters
    ----------
    case, backend
        Frozen Y or bent-tube case and the strict DFND implementation.

    Returns
    -------
    dict
        Source-bound graph, inferred center and held-out physical evaluation.
        A failed geometric criterion is retained in the recorded profile.
    """
    cfg = PROTOCOL['inputs'][case]
    topo = catalog_topology.run(case, cfg['probe_A'], backend=backend)
    data = getattr(topo, 'dfnd')
    graph = data.dfn.region_graph
    if graph is None:
        raise ValueError('The study requires a finite strict DFN')
    measured = [measure_component(graph, c['id'], BANDS) for c in graph['components']]
    # No held-out coordinate, arm direction or reference name enters inference.
    model, ref = input_profile(case)
    _check_model(data, model)
    public = catalog_topology.inspect(topo, {'pdb_sha256': cfg['pdb_sha256']}, ref)
    cells = {c['tetrahedron_id']: c['atom_indices'] for c in graph['cells']}
    nodes = [
        dict(
            id=n['id'],
            component_id=n['component_id'],
            witness_nm=n['witness_nm'],
            tetrahedron_id=n['tetrahedron_id'],
            atom_indices=cells[n['tetrahedron_id']],
            patch_ids=n['patch_ids'],
        )
        for n in graph['nodes']
    ]
    return dict(
        probe_A=cfg['probe_A'],
        model_sha256=model.digest,
        result_key=data.dfn.parameters['result_key'],
        graph=dict(
            components=measured,
            regions=nodes,
            openings=graph['openings'],
            patches=graph['patches'],
            seams=graph['seams'],
            public=public,
        ),
        evaluation=_evaluate(case, data, measured, model, ref, backend),
    )


def write_observations(
    destination: Path, *, backend: Literal['python', 'rust'] = 'python'
) -> None:
    """Save both predeclared observations together with their source identities."""
    record = dict(
        schema='topomt.benchlab.junction-observations/1',
        protocol_sha256=PROTOCOL_SHA,
        reference_sha256=sha256(
            (ARTIFACTS / 'reference.json').read_bytes()
        ).hexdigest(),
        backend=backend,
        cases={case: observe(case, backend=backend) for case in (Y, BEND)},
    )
    destination.write_text(json.dumps(record, sort_keys=True, indent=1) + '\n')
