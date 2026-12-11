"""Certify the blind branch and measure the registered chamber predictions."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.blind_flank import INPUT, PROTOCOL, config, model, position
from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.elbow_evaluation import (
    _four_distinct,
    _score_open,
    changed_balls_clear_box,
)
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.four_window_chamber_study import _carrier_graph
from devtools.benchlab.neck_control_predictions import model as straight_model
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.neck_control_scores import _component_checks
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.unequal_necks import _bounds
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.data import DFNDData

PREDICTIONS = '195e06a3effaaf83d2ccff1429e3f8f4210de4149a6846be733bd83e37d1acee'


def _single_attachment(branch: dict) -> bool:
    attachment = branch['locations']['attachment']
    tip = branch['locations']['tip']
    return (
        branch['regions'] == branch['openings'] == 1
        and attachment['free']
        and tip['free']
        and attachment['region'] == tip['region']
        and attachment['opening'] is not None
        and tip['opening'] is None
    )


def reference() -> dict:
    """Certify the open branch, original hull mouths and closed chamber."""
    _read('blind_flank_predictions_v1.json.gz', PREDICTIONS)
    cfg = config()
    radii = cfg['probe_radii_nm']
    straight = _read('neck_reference_v1.json.gz', cfg['straight_reference_sha256'])
    base_cut = straight['states']['long_arm']['cuts'][0]
    baseline = straight_model('long_arm', radii[0])
    if base_cut['hull']['model_sha256'] != baseline.digest:
        raise ValueError('The baseline volume must come from the registered long arm')
    source = model(radii[0])
    central_box, tips, windows = landmarks('long_arm', source)
    branch_box = Box(
        position(cfg['branch_lower_lattice']), position(cfg['branch_upper_lattice'])
    )
    tip = position(cfg['vacancy_lattice'])
    axis = point((tip[0], 0, 0))
    anchors = dict(attachment=position(cfg['attachment_lattice']), tip=tip)
    budget = VolumeRequest(absolute_nm3=Fraction(cfg['absolute_volume_width_nm3']))
    branch = _measure(replace(source, domain=branch_box), anchors, budget)
    cuts = []
    for i, radius in enumerate(radii):
        cut = model(radius)
        hull = _measure(cut, tips, budget if i == 0 else None)
        central = _measure(replace(cut, domain=central_box), windows, budget)
        cuts.append(dict(probe_nm=radius, hull=hull, central=central))
    opened = cuts[0]
    old_lo, old_hi = map(Fraction, base_cut['hull']['volume_nm3'])
    lo, hi = map(Fraction, opened['hull']['volume_nm3'])
    return dict(
        schema='topomt.benchlab.blind-flank.reference/1',
        unit='nm**3',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        predictions_sha256=PREDICTIONS,
        straight_reference_sha256=cfg['straight_reference_sha256'],
        cuts=cuts,
        branch=branch,
        one_branch_attachment=_single_attachment(branch),
        lateral_centerline=segment_is_free(source, axis, tip)
        and not point_is_free(baseline, tip),
        open_chamber_equals_straight=changed_balls_clear_box(
            baseline, source, central_box
        ),
        exterior_growth_nm3=_bounds(lo - old_hi, hi - old_lo),
        four_distinct_open_mouths_and_windows=_four_distinct(opened['hull'])
        and _four_distinct(opened['central']),
        closed_central_boundaries=[c['central']['openings'] == 0 for c in cuts[1:]],
    )


def _graph_change(baseline: DFNDData, branch: DFNDData, exterior_carriers: set) -> dict:
    before = _carrier_graph(baseline.dfn.region_graph)
    after = _carrier_graph(branch.dfn.region_graph)
    if before['status'] != 'measured' or after['status'] != 'measured':
        return dict(
            status='unresolved_carrier_identity',
            before=before['status'],
            after=after['status'],
        )
    added = set(after['nodes']) - set(before['nodes'])
    new_edges = set(map(tuple, after['edges'])) - set(map(tuple, before['edges']))
    return dict(
        status='measured',
        before=[len(before[k]) for k in ('nodes', 'edges', 'mouths')],
        after=[len(after[k]) for k in ('nodes', 'edges', 'mouths')],
        baseline_sha256=before['sha256'],
        treated_sha256=after['sha256'],
        added_east_carriers=sorted(added & exterior_carriers),
        added_east_adjacent_pairs=sorted(
            edge for edge in new_edges if set(edge) <= exterior_carriers
        ),
    )


def _east_anchors(source: Model, data: DFNDData, box: Box) -> tuple[dict, set]:
    graph = data.dfn.region_graph
    assert graph is not None
    xyz = {a.source_id: a.center for a in source.atoms}
    cells = {
        c['tetrahedron_id']: tuple(sorted(c['atom_indices'])) for c in graph['cells']
    }
    east = {
        carrier
        for carrier in cells.values()
        if all(xyz[a][0] >= box.upper[0] for a in carrier)
        and any(xyz[a][0] > box.upper[0] for a in carrier)
    }
    owners = {n['id']: cells[n['tetrahedron_id']] for n in graph['nodes']}
    cfg = config()
    anchors = {}
    for name, key in [('attachment', 'attachment_lattice'), ('tip', 'vacancy_lattice')]:
        loc = locate_anchor(
            data, puw.quantity(list(position(cfg[key])), 'nm'), backend='python'
        )
        ids = loc['region_ids']
        anchors[name] = dict(
            access=loc['access'],
            regions=ids,
            east_carriers=sorted({owners[i] for i in ids if owners[i] in east}),
        )
    return anchors, east


def evaluate(reference_file: Path) -> dict:
    """Score frozen selections with an independent, singly attached reference."""
    prediction = _read('blind_flank_predictions_v1.json.gz', PREDICTIONS)['prediction']
    raw = reference_file.read_bytes()
    ref = json.loads(gzip.decompress(raw))
    if (
        ref['input_sha256'],
        ref['protocol_sha256'],
        ref['predictions_sha256'],
        ref['straight_reference_sha256'],
    ) != (INPUT, PROTOCOL, PREDICTIONS, config()['straight_reference_sha256']):
        raise ValueError('The physical reference has different source identities')
    radius = prediction['cuts'][0]['probe_nm']
    source = model(radius)
    data = native_data(source, backend='python')
    if data.dfn.parameters['result_key'] != prediction['cuts'][0]['result_key']:
        raise ValueError('Different open graph used for scoring')
    box, _, _ = landmarks('long_arm', source)
    anchors, east = _east_anchors(source, data, box)
    baseline = native_data(straight_model('long_arm', radius), backend='python')
    result = dict(
        schema='topomt.benchlab.blind-flank.scores/1',
        unit='nm**3',
        predictions_sha256=PREDICTIONS,
        reference_sha256=sha256(raw).hexdigest(),
        status=prediction['status'],
        checks=_component_checks(source, box, prediction, ref, data),
        graph_change=_graph_change(baseline, data, east),
        native_branch_anchors=anchors,
    )
    physical_control = (
        ref['one_branch_attachment']
        and ref['lateral_centerline']
        and ref['open_chamber_equals_straight']['certified']
        and Fraction(ref['exterior_growth_nm3'][0]) > 0
        and ref['four_distinct_open_mouths_and_windows']
        and all(ref['closed_central_boundaries'])
    )
    if prediction['status'] == 'selected':
        if physical_control:
            result.update(_score_open(source, box, data, prediction, ref['cuts'][0]))
        else:
            result['status'] = 'unqualified_reference_geometry'
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='step', required=True)
    commands.add_parser('reference').add_argument('output', type=Path)
    score = commands.add_parser('score')
    score.add_argument('reference', type=Path)
    score.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.step == 'reference':
        args.output.write_bytes(
            gzip.compress(
                json.dumps(reference(), sort_keys=True, separators=(',', ':')).encode(),
                mtime=0,
            )
        )
    else:
        args.output.write_text(
            json.dumps(evaluate(args.reference), sort_keys=True, indent=1) + '\n'
        )
