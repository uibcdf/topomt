"""Measure open footprints against fixed boxes on the five chamber meshes."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import branch_mesh as study
from devtools.benchlab import branch_mesh_check as check
from devtools.benchlab import span_history
from devtools.benchlab.branch_attachment import _anchors, _matches
from devtools.benchlab.chamber_boundary_sections import _nearby
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.multiarm_chamber import CASE
from devtools.benchlab.probe_access_volumes import _sum, native_data
from devtools.benchlab.regional_volumes import regional_volumes
from devtools.benchlab.unequal_necks import _bounds
from devtools.benchlab.window_partition import _clipped
from devtools.reference_validator.model import Box, Tetrahedron, point
from topomt._ackredit import attributed
from topomt.dfnd.mouth_profile import _crossing_kernel

PROTOCOL = 'f409b583291f946b3558e19321f1d270feda29aea5189fdad609985d469eb690'


def receive(name: str) -> tuple:
    """Rebuild the strict graph and require the archived topology and witnesses."""
    if (
        sha256((CASE / 'branch_measures_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The branch measures protocol changed')
    row = check.results()['cases'][name]
    model = study.models(name)[0]
    data = native_data(model, backend='python')
    graph = data.dfn.region_graph
    if graph is None:
        raise ValueError('Missing strict graph')
    (component,) = graph['components']
    edges, _ = _crossing_kernel(graph, component)
    if (
        data.dfn.parameters['result_key'] != row['walk']['open_result_key']
        or json.loads(json.dumps(study._witnesses(graph))) != row['witnesses']['open']
        or edges != study.prior._counts(row['walk']['edges'])
    ):
        raise ValueError('Changed open mesh')
    return model, graph, row['walk']


def _boxes():
    base = study.models('original')[0]
    spans = span_history._supports(base)
    half = Fraction(1, 8)
    return {
        k: Box(point([-half] * 3), point([half] * 3)) if k == 'center' else spans[k][2]
        for k in _anchors()
    }


def footprints(walk: dict) -> dict:
    """Recover all five disjoint targets and starts from the frozen comparison."""
    arms = walk['arms']
    center = arms['east']['footprints']['center']
    if arms['north']['footprints']['center'] != center:
        raise ValueError('The two center targets differ')
    return {
        'center': set(center),
        **{
            f'{arm}_{i}': set(row['footprints'][key])
            for arm, row in arms.items()
            for i, key in enumerate(('first', 'outer'), 1)
        },
    }


def _record(v):
    return _bounds(v.lower, v.upper)


def overlap(total: dict, inside: dict, groups: dict, name: str) -> dict:
    """Measure free volume in both supports and each difference in nm³."""
    selected = groups[name]
    union = set().union(*groups.values())
    if len(union) != sum(map(len, groups.values())) or not union <= total.keys():
        raise ValueError('Invalid or overlapping footprints')
    if total.keys() != inside.keys() or any(
        inside[i].lower > total[i].upper for i in total
    ):
        raise ValueError('The box must be a subset of the original support')

    def part(ids):
        return _sum(inside[i] for i in ids)

    shared = part(selected)
    full = _sum(total[i] for i in selected)
    return dict(
        shared=_record(shared),
        outside=_record((full - shared).clip(Fraction(), full.upper)),
        missed=_record(part(inside.keys() - selected)),
        other=_record(part(union - selected)),
        none=_record(part(inside.keys() - union)),
    )


def _verify_split(model, graph, c, volumes):
    atoms = {a.source_id: a for a in model.atoms}
    domain = Tetrahedron(tuple(atoms[i].center for i in c['atom_indices']))
    clipped = replace(
        model, domain=domain, atoms=_nearby(model, domain.vertices, model.probe)
    )
    anchors = {
        str(i): point(list(map(Fraction, graph['nodes'][i]['witness_nm'])))
        for i in c['region_ids']
    }
    proof = _measure(clipped, anchors, span_history.BUDGET)
    regions = {v['id']: v['volume_nm3'] for v in proof['components']}
    labels = {i: proof['locations'][str(i)]['region'] for i in c['region_ids']}
    if (
        len(labels) != len(regions)
        or set(labels.values()) != regions.keys()
        or any(not _matches(_record(volumes[i]), regions[r]) for i, r in labels.items())
    ):
        raise ArithmeticError('Independent split volume or ownership differs')
    return proof


@attributed('dfnd', route='benchlab')
def measure(name: str) -> dict:
    """Integrate open nodes in the hull and boxes, checking each split independently."""
    model, graph, walk = receive(name)
    groups = footprints(walk)
    whole, total = regional_volumes(model, graph)
    if any(v.lower <= 0 for v in total.values()):
        raise ArithmeticError('Unresolved whole node volume')
    splits = {
        c['tetrahedron_id']: _verify_split(model, graph, c, total)
        for c in graph['cells']
        if len(c['region_ids']) > 1
    }
    coverage, sections = {}, {}
    for key, box in _boxes().items():
        _, inside = regional_volumes(model, graph, box)
        coverage[key] = overlap(total, inside, groups, key)
        sections[key] = {i: _record(v) for i, v in inside.items() if v.upper > 0}
    return dict(
        key=walk['open_result_key'],
        whole_nm3=_record(whole),
        nodes_nm3={i: _record(v) for i, v in total.items()},
        sections_nm3=sections,
        splits=splits,
        coverage=coverage,
    )


def assemble(cases: dict) -> dict:
    """Reconcile each box with a common independent reference on the parent geometry."""
    if set(cases) != set(check.results()['cases']):
        raise ValueError('All five meshes required')
    model = study.models('original')[0]
    hull = _measure(model, _anchors(), span_history.BUDGET)
    boxes = {
        k: _measure(_clipped(model, b), {k: _anchors()[k]}, span_history.BUDGET)
        for k, b in _boxes().items()
    }
    for row in cases.values():
        if not _matches(row['whole_nm3'], hull['volume_nm3']):
            raise ArithmeticError('Full accessible volume changed')
        for k, b in boxes.items():
            parts = list(row['sections_nm3'][k].values())
            summed = [sum(map(Fraction, side)) for side in zip(*parts, strict=True)]
            if not _matches(b['volume_nm3'], summed):
                raise ArithmeticError(
                    'Fixed box volume differs from its independent reference'
                )
    return dict(
        schema='topomt.benchlab.branch-support/1',
        protocol_sha256=PROTOCOL,
        results_sha256=check.RESULTS,
        boxes=boxes,
        hull=hull,
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, assemble({k: measure(k) for k in check.results()['cases']}))
