"""Measure the minimum chamber error attainable by selecting whole DFN regions."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.chamber_lineage_evaluation import _read, _sum_bounds
from devtools.benchlab.component_scoped_evaluation import PREDICTIONS, REFERENCE
from devtools.benchlab.elbow_evaluation import location
from devtools.benchlab.four_window_chamber_reference import CASE, _measure, spec
from devtools.benchlab.four_window_chamber_study import (
    _agree,
    _chamber_carrier_partition,
)
from devtools.benchlab.geometric_vote_evaluation import HELD_REFERENCE
from devtools.benchlab.geometric_vote_evaluation import (
    PREDICTIONS as GEOMETRIC_PREDICTIONS,
)
from devtools.benchlab.geometric_votes import held_out
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.offset_window import model
from devtools.benchlab.offset_window_evaluation import PREDICTIONS as PAIRED_PREDICTIONS
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.unequal_necks import _bounds
from devtools.reference_validator.model import Box, Model, Tetrahedron, point
from devtools.reference_validator.verify.geometry import contains
from devtools.reference_validator.volume_request import VolumeRequest
from topomt.dfnd._component_graph import _distances, _incidence, _partition
from topomt.tools.features import FeatureExtentReference

PROTOCOL = 'e4cc92894dbb5340394278ce302ed7f82f02b357f6fe50e27637b27065c3e307'
OFFSET_SCORES = '1abc485a0a1b08f6bb498ee5fec3a955b3cbb2076681673868d9e34cb09fb8ae'
STRAIGHT_SCORES = '7e8037eff5fa7894127d479d8e9f6bc1603dcc44e22a2879d5add06c1ebe0cd2'
SOUTH_PROTOCOL = '0f0c3aad96af1f1260c8e1464ee7e2b6a74e42e46f3c49a1c83cd49d8e95a264'
GEOMETRIC_SCORES = '89e6168bba99b0e9fce33d2fce4942ec7d90c0dcbdff676124aaa20cb940edf5'


def _minimum_selection(parts: dict) -> tuple[list[int], list[int]]:
    """Select each certified cheaper option and flag overlapping cost intervals."""
    selected, unresolved = [], []
    for region, (inside, outside) in sorted(parts.items()):
        if inside[1] <= outside[0]:
            continue
        if outside[1] <= inside[0]:
            selected.append(region)
            continue
        unresolved.append(region)
        # Keep a candidate even if these bounds cannot decide the optimal choice.
        if outside[1] < inside[1]:
            selected.append(region)
    return selected, unresolved


def _crossed_planes(box: Box, corners: list) -> list[str]:
    """List the box planes a carrier can extend beyond."""
    planes = []
    for i, axis in enumerate('xyz'):
        if min(p[i] for p in corners) < box.lower[i]:
            planes.append(f'{axis}-')
        if max(p[i] for p in corners) > box.upper[i]:
            planes.append(f'{axis}+')
    return planes


def _extent(score: dict) -> dict:
    return {
        name: _bounds(*score[name])
        for name in ('captured', 'missed', 'excess', 'symmetric_difference')
    }


def _split_volume(
    source: Model, corners: tuple, nodes: dict, whole: tuple, expected: set
) -> tuple[dict, dict]:
    """Assign each witnessed native region an independently checked local volume."""
    local = replace(source, domain=Tetrahedron(corners))
    anchors = {
        str(i): point(list(map(Fraction, nodes[i]['witness_nm']))) for i in expected
    }
    budget = VolumeRequest(absolute_nm3=Fraction(spec()['absolute_volume_width_nm3']))
    receipt = _measure(local, anchors, budget)
    locations = receipt['locations']
    found = {r['region'] for r in locations.values() if r['free']}
    volumes = {r['id']: r['volume_nm3'] for r in receipt['components']}
    if (
        len(found) != len(expected)
        or found != volumes.keys()
        or not all(r['free'] for r in locations.values())
        or not _agree(receipt['volume_nm3'], _bounds(*whole))
    ):
        raise ValueError('Independent tetrahedron did not allocate every split region')
    return {
        i: tuple(map(Fraction, volumes[locations[str(i)]['region']]))
        for i in sorted(expected)
    }, receipt


def _crossing_parts(inside: tuple, outside: tuple, volumes: dict, active: set) -> dict:
    """Enclose each active region's shares using both carrier totals."""
    whole_upper = sum(v[1] for v in volumes.values())
    active_upper = sum(volumes[i][1] for i in active)
    parts = {}
    for i in sorted(active):
        lo, hi = volumes[i]
        inner = (
            max(Fraction(), lo - outside[1], inside[0] - (active_upper - hi)),
            min(hi, inside[1]),
        )
        outer = (
            max(Fraction(), lo - inner[1], outside[0] - (whole_upper - hi)),
            min(hi - inner[0], outside[1]),
        )
        if inner[0] > inner[1] or outer[0] > outer[1]:
            raise ArithmeticError('Regional and carrier volume bounds are inconsistent')
        parts[i] = inner, outer
    return parts


def _case_limit(
    source: Model,
    prediction: dict,
    cut: dict,
    saved: dict,
    *,
    methods: tuple[str, ...] = ('relative', 'relative_or_tied'),
    record_hops: bool = False,
    bound_crossing: bool = False,
    section: Box | None = None,
) -> dict:
    box = section if section is not None else landmarks('long_arm', source)[0]
    data = native_data(source, backend='python')
    key = data.dfn.parameters['result_key']
    if (
        key != prediction['cuts'][0]['result_key']
        or source.digest != cut['hull']['model_sha256']
    ):
        raise ValueError(
            'The partition and independent reference must use the frozen model'
        )
    graph = data.dfn.region_graph
    assert graph is not None
    (component,) = [c for c in graph['components'] if len(c['opening_ids']) == 4]
    if prediction.get('open_component_id', component['id']) != component['id']:
        raise ValueError(
            'The four-mouth component differs from the recorded prediction'
        )
    active = set(component['region_ids'])
    members, carriers, partition = _chamber_carrier_partition(
        source, graph, box, cut['central']
    )
    whole = _sum_bounds(_bounds(*side) for part in partition.values() for side in part)
    if not _agree(whole, cut['hull']['volume_nm3']):
        raise ValueError(
            'The carrier volumes do not recover the independently checked hull'
        )
    if any(
        inside[1] and members[t].isdisjoint(active)
        for t, (inside, _) in partition.items()
    ):
        raise ValueError(
            'Free space inside the central box is present outside the selected component'
        )
    by_region = {i: t for t, ids in members.items() for i in ids if i in active}
    coordinates = {a.source_id: a.center for a in source.atoms}
    split_receipts, unresolved_splits = {}, []
    crossing_receipts = {}
    parts = {}
    nodes = {n['id']: n for n in graph['nodes']}
    for t, ids in sorted(members.items()):
        if ids.isdisjoint(active):
            continue
        if len(ids) == 1:
            (i,) = ids
            parts[i] = partition[t]
            continue
        corners = tuple(coordinates[i] for i in carriers[t])
        if ids <= active and all(contains(box, xyz) for xyz in corners):
            local, receipt = _split_volume(source, corners, nodes, partition[t][0], ids)
            parts.update({i: (v, (Fraction(), Fraction())) for i, v in local.items()})
            split_receipts[t] = receipt
        elif bound_crossing:
            inside, outside = partition[t]
            total = inside[0] + outside[0], inside[1] + outside[1]
            local, receipt = _split_volume(source, corners, nodes, total, ids)
            parts.update(_crossing_parts(inside, outside, local, ids & active))
            crossing_receipts[t] = receipt
        else:
            unresolved_splits.append(t)
    if unresolved_splits:
        return dict(
            status='unresolved_split_carriers', unresolved_tetrahedra=unresolved_splits
        )
    inside_bounds = _sum_bounds(_bounds(*v[0]) for v in parts.values())
    central_bounds = cut['central']['volume_nm3']
    sums_agree = _agree(inside_bounds, central_bounds)
    if bound_crossing:
        a, b = map(Fraction, inside_bounds)
        c, d = map(Fraction, central_bounds)
        sums_agree = max(a, c) <= min(b, d)
    if not sums_agree:
        raise ArithmeticError(
            'The regional measurements do not reconcile with the central box'
        )
    selected, unresolved = _minimum_selection(parts)
    support_key = key + '/regions'
    reference = FeatureExtentReference(
        parts,
        unit='nm**3',
        support_key=support_key,
        reference_key=cut['central']['volume_certificate_sha256'],
    )
    score = reference.compare(selected, support_key=support_key)
    floor_lo, floor_hi = score['minimum_union_error']
    if not unresolved and score['minimum_union_error'] != score['symmetric_difference']:
        raise ArithmeticError(
            'The selected union does not attain the certified minimum'
        )
    adjacency, _, _ = _incidence(graph, component)
    groups = _partition(adjacency, selected)
    policies = {}
    for method in methods:
        old_ids = prediction['supports'][method]
        current = reference.compare(old_ids, support_key=support_key)
        totals = _extent(current)
        if any(
            not _agree(totals[k], saved[method][k])
            for k in ('captured', 'missed', 'excess')
        ):
            raise ValueError(
                f'Per-region volumes do not replay the frozen {method} support'
            )
        lo, hi = current['symmetric_difference']
        policies[method] = dict(
            **totals,
            avoidable_nm3=_bounds(
                max(Fraction(), lo - floor_hi), max(Fraction(), hi - floor_lo)
            ),
            regions_added=sorted(set(selected) - set(old_ids)),
            regions_removed=sorted(set(old_ids) - set(selected)),
        )
    regions = {}
    for i, (inside, outside) in parts.items():
        atom_ids = sorted(carriers[by_region[i]])
        kind = location(
            dict(status='measured', captured=_bounds(*inside), excess=_bounds(*outside))
        )
        regions[i] = dict(
            atoms=atom_ids,
            location=kind,
            inside_nm3=_bounds(*inside),
            outside_nm3=_bounds(*outside),
            possible_exterior_planes=_crossed_planes(
                box, [coordinates[j] for j in atom_ids]
            ),
        )
    result = dict(
        status='bounded' if unresolved else 'minimum_attained',
        result_key=key,
        open_component_id=component['id'],
        reference_key=cut['central']['volume_certificate_sha256'],
        minimum_error_nm3=_bounds(floor_lo, floor_hi),
        selected_regions=selected,
        unresolved_regions=unresolved,
        connected_groups=groups,
        selection=_extent(score),
        policies=policies,
        regions=regions,
        measured_contained_splits=split_receipts,
    )
    if record_hops:
        central = _distances(adjacency, prediction['supports']['footprint'])
        competitors = _distances(
            adjacency, prediction['lineage']['selection']['competing']
        )
        result['hop_distances'] = {
            i: dict(chamber=central[i], competitors=competitors[i]) for i in parts
        }
    if bound_crossing:
        result['bounded_crossing_splits'] = crossing_receipts
    return result


def evaluate() -> dict:
    """Compare the offset and matched straight geometries with the same definition."""
    if (
        sha256((CASE / 'whole_region_limit_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The whole-region protocol has changed')
    reference = _read('offset_window_reference_v1.json.gz', REFERENCE)
    offset = _read('component_lineage_predictions_v1.json.gz', PREDICTIONS)['offset']
    straight = _read('offset_window_predictions_v1.json.gz', PAIRED_PREDICTIONS)[
        'states'
    ]['straight']
    offset_scores = _read('component_lineage_scores_v1.json', OFFSET_SCORES)
    straight_scores = _read('offset_window_scores_v1.json', STRAIGHT_SCORES)['states'][
        'straight'
    ]
    return dict(
        schema='topomt.benchlab.whole-region-limit/1',
        unit='nm**3',
        protocol_sha256=PROTOCOL,
        reference_sha256=REFERENCE,
        predictions_sha256=dict(offset=PREDICTIONS, straight=PAIRED_PREDICTIONS),
        states={
            state: _case_limit(
                model(state, p['cuts'][0]['probe_nm']),
                p,
                reference['states'][state]['cuts'][0],
                s['scores'],
            )
            for state, p, s in [
                ('straight', straight, straight_scores),
                ('offset', offset, offset_scores),
            ]
        },
    )


def evaluate_south_offset() -> dict:
    """Diagnose the open south-offset error using the frozen DFN and reference."""
    if (
        sha256(
            (CASE / 'south_offset_region_limit_protocol.md').read_bytes()
        ).hexdigest()
        != SOUTH_PROTOCOL
    ):
        raise ValueError('The south-offset protocol has changed')
    predictions = _read('geometric_votes_predictions_v1.json.gz', GEOMETRIC_PREDICTIONS)
    reference = _read('geometric_votes_reference_v1.json.gz', HELD_REFERENCE)
    comparison = _read('geometric_votes_scores_v1.json.gz', GEOMETRIC_SCORES)
    if (
        reference['predictions_sha256'] != GEOMETRIC_PREDICTIONS
        or comparison['predictions_sha256'] != GEOMETRIC_PREDICTIONS
        or comparison['references_sha256']['held_out'] != HELD_REFERENCE
        or not comparison['states']['held_out']['qualified_geometry']
    ):
        raise ValueError(
            'The south-offset receipts must share the same qualified model'
        )
    prediction = predictions['states']['held_out']
    cut = reference['cuts'][0]
    source = held_out(cut['probe_nm'])
    result = _case_limit(
        source,
        prediction,
        cut,
        comparison['states']['held_out']['scores'],
        methods=('relative_or_tied',),
        record_hops=True,
    )
    return dict(
        schema='topomt.benchlab.south-offset-region-limit/1',
        unit='nm**3',
        probe_nm=cut['probe_nm'],
        protocol_sha256=SOUTH_PROTOCOL,
        predictions_sha256=GEOMETRIC_PREDICTIONS,
        reference_sha256=HELD_REFERENCE,
        previous_scores_sha256=GEOMETRIC_SCORES,
        result=result,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--south-offset', action='store_true')
    args = parser.parse_args()
    result = evaluate_south_offset() if args.south_offset else evaluate()
    args.output.write_text(json.dumps(result, sort_keys=True, indent=1) + '\n')
