"""Validate the laterally displaced window and score available graph predictions."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab.chamber_lineage_evaluation import _read, inside_components
from devtools.benchlab.elbow_evaluation import _four_distinct, _score_open
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.neck_control_scores import _component_checks
from devtools.benchlab.offset_window import INPUT, PROTOCOL, STATES, config, model
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.unequal_necks import _bounds
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import (
    contains,
    point_is_free,
    segment_is_free,
)
from devtools.reference_validator.volume_request import VolumeRequest
from topomt import pyunitwizard as puw
from topomt.dfnd.data import DFNDData

PREDICTIONS = '266c6afcb2cd8a4c1ebbbbfe61bfa0fe5ae559a844850b6377838df059b1d6f1'


def _east_path(state: str, source: Model) -> tuple:
    _, tips, windows = landmarks('long_arm', source)
    if state == 'straight':
        return tips['center'], windows['east'], tips['east']
    cfg = config()
    h = Fraction(cfg['spacing_nm'])
    return tuple(
        point([h * Fraction(v) for v in p]) for p in cfg['offset_path_lattice']
    )


def _check_open_paths(state: str) -> dict:
    source = model(state, config()['probe_radii_nm'][0])
    _, _, windows = landmarks('long_arm', source)
    return dict(
        east_path_free=all(
            segment_is_free(source, a, b)
            for a, b in pairwise(_east_path(state, source))
        ),
        old_aperture_free=point_is_free(source, windows['east']),
    )


def _center_mouths(cut: dict) -> bool:
    locations = cut['locations']
    mouths = [v['opening'] for k, v in locations.items() if k != 'center']
    return (
        None not in mouths
        and len(set(mouths)) == len(mouths) == cut['openings'] == 4
        and all(
            v['free'] and v['region'] == locations['center']['region']
            for v in locations.values()
        )
    )


def reference() -> dict:
    """Check both whole hulls, then check the treatment's shifted aperture."""
    _read('offset_window_predictions_v1.json.gz', PREDICTIONS)
    cfg = config()
    previous = _read('neck_reference_v1.json.gz', cfg['straight_reference_sha256'])
    old_cuts = {v['probe_nm']: v for v in previous['states']['long_arm']['cuts']}
    budget = VolumeRequest(absolute_nm3=Fraction(cfg['absolute_volume_width_nm3']))
    states = {}
    for state in STATES:
        cuts = []
        for i, radius in enumerate(cfg['probe_radii_nm']):
            source = model(state, radius)
            box, tips, windows = landmarks('long_arm', source)
            windows['east'] = _east_path(state, source)[1]
            if state == 'straight' and radius in old_cuts:
                hull, central = (old_cuts[radius][k] for k in ('hull', 'central'))
            else:
                hull = _measure(source, tips, budget if i == 0 else None)
                central = _measure(replace(source, domain=box), windows, budget)
            if (
                hull['model_sha256'] != source.digest
                or central['model_sha256'] != replace(source, domain=box).digest
            ):
                raise ValueError(
                    'The physical receipt has different source atoms or limits'
                )
            cuts.append(dict(probe_nm=radius, hull=hull, central=central))
        opened = cuts[0]
        states[state] = dict(
            cuts=cuts,
            **_check_open_paths(state),
            center_has_four_mouths=_center_mouths(opened['hull']),
            one_open_hull_region=_four_distinct(opened['hull']),
            one_open_central_region=_four_distinct(opened['central']),
            closed_central_boundaries=[r['central']['openings'] == 0 for r in cuts[1:]],
        )
    old_lo, old_hi = map(
        Fraction, states['straight']['cuts'][0]['central']['volume_nm3']
    )
    lo, hi = map(Fraction, states['offset']['cuts'][0]['central']['volume_nm3'])
    return dict(
        schema='topomt.benchlab.offset-window.reference/1',
        unit='nm**3',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        predictions_sha256=PREDICTIONS,
        straight_reference_sha256=cfg['straight_reference_sha256'],
        offset_minus_straight_central_nm3=_bounds(lo - old_hi, hi - old_lo),
        states=states,
    )


def _open_component_receiving(
    source: Model, box: Box, data: DFNDData, hull: dict
) -> dict:
    """Check native open-component witnesses against independently enumerated regions."""
    graph = data.dfn.region_graph
    assert graph is not None
    proof = topology_certificate(source)
    checker = CheckedTopology(source, proof)
    points = {
        str(n['id']): point(list(map(Fraction, n['witness_nm'])))
        for n in graph['nodes']
    }
    locations_by_id = {}
    items = list(points.items())
    for start in range(0, len(items), 32):
        checked = checker.query_anchors(
            anchors=dict(items[start : start + 32]), pairs=[]
        )
        if checked['topology_certificate_sha256'] != hull['topology_sha256']:
            raise ValueError(
                'Witness check must receive the same independently checked hull'
            )
        locations_by_id.update(checked['locations'])
    matches = []
    for component in graph['components']:
        ids = [str(i) for i in component['region_ids']]
        locations = [locations_by_id[i] for i in ids]
        refs = {loc['region_id'] for loc in locations}
        matched = None
        if len(refs) == 1 and all(loc['point_state'] == 'free' for loc in locations):
            matched = next(iter(refs))
        matches.append(
            dict(
                component_id=component['id'],
                reference_region=matched,
                openings=len(component['opening_ids']),
                witnesses=len(ids),
                witnesses_in_central_box=sum(contains(box, points[i]) for i in ids),
            )
        )
    targets = {row['reference_region'] for row in matches}
    return dict(
        all_components_match=targets == set(hull['incidence'])
        and len(targets) == len(matches)
        and all(
            len(hull['incidence'][m['reference_region']]) == m['openings']
            for m in matches
        ),
        matches=matches,
    )


def evaluate(reference_file: Path) -> dict:
    """Retain the native abstention or score the frozen prediction where qualified."""
    predictions = _read('offset_window_predictions_v1.json.gz', PREDICTIONS)['states']
    raw = reference_file.read_bytes()
    refs = json.loads(gzip.decompress(raw))
    if (
        refs['input_sha256'],
        refs['protocol_sha256'],
        refs['predictions_sha256'],
        refs['straight_reference_sha256'],
    ) != (INPUT, PROTOCOL, PREDICTIONS, config()['straight_reference_sha256']):
        raise ValueError('The reference has different source identities')
    states = {}
    for state, prediction in predictions.items():
        ref = refs['states'][state]
        source = model(state, prediction['cuts'][0]['probe_nm'])
        data = native_data(source, backend='python')
        if data.dfn.parameters['result_key'] != prediction['cuts'][0]['result_key']:
            raise ValueError('Different open graph used for scoring')
        box, _, _ = landmarks('long_arm', source)
        qualified = (
            ref['east_path_free']
            and ref['old_aperture_free'] == (state == 'straight')
            and ref['one_open_hull_region']
            and ref['one_open_central_region']
            and all(ref['closed_central_boundaries'])
        )
        checks = _component_checks(source, box, prediction, ref, data)
        row = dict(
            status=prediction['status'],
            qualified_geometry=qualified,
            checks=checks,
        )
        if state == 'offset':
            row['open_component_receiving'] = _open_component_receiving(
                source, box, data, ref['cuts'][0]['hull']
            )
            for cut, check in zip(ref['cuts'][1:], checks[1:], strict=True):
                if 'inside' not in check and cut['central']['openings'] == 0:
                    r = cut['probe_nm']
                    closed = data.at_probe(
                        puw.quantity(r, 'nm'), backend='python', workers=1
                    )
                    check['inside'] = inside_components(
                        model(state, r),
                        closed.dfn.region_graph,
                        box,
                        central_openings=0,
                    )
        if prediction['status'] == 'selected' and qualified:
            row.update(_score_open(source, box, data, prediction, ref['cuts'][0]))
        states[state] = row
    return dict(
        schema='topomt.benchlab.offset-window.scores/1',
        unit='nm**3',
        predictions_sha256=PREDICTIONS,
        reference_sha256=sha256(raw).hexdigest(),
        states=states,
    )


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
