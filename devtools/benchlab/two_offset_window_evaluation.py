"""Independently qualify and score the frozen two-window chamber transfer."""

import argparse
import gzip
import json
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab.closing_connection_evaluation import (
    _comparison,
    _regional_reference,
)
from devtools.benchlab.closing_connection_reference import check_endpoint
from devtools.benchlab.elbow_evaluation import _four_distinct, _score_open
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.neck_control_scores import _component_checks
from devtools.benchlab.offset_window_evaluation import (
    _center_mouths,
    _open_component_receiving,
)
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.two_offset_windows import CASE, INPUT, PROTOCOL, config, model
from devtools.benchlab.whole_region_limit import _case_limit, _extent
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest

PREDICTIONS = 'fbd5c911dac3d27f5472c439f82da6e84c8f4b80644cfa30d5399ec647530fa9'
BOUNDS_PROTOCOL = '703b35882e757107dea64d21a351c797cee66a0f439bbf4441ff56d25308e9b7'


def _predictions() -> dict:
    raw = (CASE / 'predictions_v1.json.gz').read_bytes()
    if sha256(raw).hexdigest() != PREDICTIONS:
        raise ValueError('The two-window prediction differs from its frozen archive')
    predictions = json.loads(gzip.decompress(raw))
    if (predictions['input_sha256'], predictions['protocol_sha256']) != (
        INPUT,
        PROTOCOL,
    ):
        raise ValueError('The prediction must use the registered two-window fixture')
    return predictions


def _landmarks(source: Model) -> tuple[Box, dict, dict, dict]:
    cfg = config()
    h = Fraction(cfg['spacing_nm'])
    box, tips, windows = landmarks('long_arm', source)
    paths = {n: [tips['center'], windows[n], tips[n]] for n in ('north', 'south')}
    for name, sign in [('east', 1), ('west', -1)]:
        shift = h * Fraction(cfg['offsets_y_in_lattice_units'][name])
        windows[name] = point((sign * h, shift, 0))
        paths[name] = [
            tips['center'],
            windows[name],
            point((sign * 2 * h, 0, 0)),
            tips[name],
        ]
    return box, tips, windows, paths


def reference() -> dict:
    """Verify paths, central windows, full-hull components and free volumes."""
    predicted = _predictions()['baseline']
    cfg = config()
    request = VolumeRequest(absolute_nm3=Fraction(cfg['absolute_volume_width_nm3']))
    cuts = []
    for i, r in enumerate(cfg['probe_radii_nm']):
        source = model(r)
        if predicted['cuts'][i]['model_sha256'] != source.digest:
            raise ValueError('The physical and predicted probe cuts must match')
        box, tips, windows, paths = _landmarks(source)
        hull = _measure(source, tips, request if i == 0 else None)
        center = _measure(replace(source, domain=box), windows, request)
        cuts.append(dict(probe_nm=r, hull=hull, central=center))
    source = model(cuts[0]['probe_nm'])
    _, _, _, paths = _landmarks(source)
    path_free = {
        name: all(segment_is_free(source, a, b) for a, b in pairwise(path))
        for name, path in paths.items()
    }
    h = Fraction(cfg['spacing_nm'])
    return dict(
        schema='topomt.benchlab.two-offset-windows.reference/1',
        input_sha256=INPUT,
        predictions_sha256=PREDICTIONS,
        unit='nm**3',
        cuts=cuts,
        open_paths=path_free,
        old_axis_free={
            'east': point_is_free(source, point((h, 0, 0))),
            'west': point_is_free(source, point((-h, 0, 0))),
        },
        center_has_four_mouths=_center_mouths(cuts[0]['hull']),
        one_open_central_region=_four_distinct(cuts[0]['central']),
        sealed_central=[
            c['central']['openings'] == 0 and c['central']['regions'] == 1
            for c in cuts[1:]
        ],
    )


def evaluate(reference_file: Path, *, bound_crossing: bool = False) -> dict:
    """Score the frozen baseline and refined candidates against both volume bounds."""
    frozen = _predictions()
    prior = frozen['baseline']
    raw = reference_file.read_bytes()
    ref = json.loads(gzip.decompress(raw))
    if (ref['input_sha256'], ref['predictions_sha256']) != (INPUT, PREDICTIONS):
        raise ValueError('Physical reference must receive the registered prediction')
    source = model(prior['cuts'][0]['probe_nm'])
    box, _, _, _ = _landmarks(source)
    base = native_data(source, backend='python')
    checks = _component_checks(source, box, prior, ref, base)
    qualified = (
        all(ref['open_paths'].values())
        and ref['center_has_four_mouths']
        and ref['one_open_central_region']
        and all(ref['sealed_central'])
    )
    closed_agreement = qualified and all(c.get('identity_agrees') for c in checks[1:])
    result = dict(
        schema='topomt.benchlab.two-offset-windows.scores/1',
        predictions_sha256=PREDICTIONS,
        reference_sha256=sha256(raw).hexdigest(),
        unit='nm**3',
        status=frozen['status'],
        qualified_geometry=qualified,
        closed_lineage_agrees=closed_agreement,
        checks=checks,
    )
    if not qualified:
        return dict(result, status='unqualified_geometry')
    if frozen['status'] != 'measured':
        return result
    if not closed_agreement or not all(c['incidence_agrees'] for c in checks):
        return dict(result, status='incidence_or_lineage_disagreement')
    coarse, refined = frozen['sweep'], frozen['refined']
    supports = {
        'baseline': prior['supports']['relative_or_tied'],
        'coarse': coarse['selected'],
        'refined': refined['selected'],
    }
    if bound_crossing:
        if (
            sha256((CASE / 'region_bounds_protocol.md').read_bytes()).hexdigest()
            != BOUNDS_PROTOCOL
        ):
            raise ValueError('The additional bounds require their registered protocol')
        hull = ref['cuts'][0]['hull']
        receiving = _open_component_receiving(source, box, base, hull)
        center = hull['locations']['center']['region']
        if not receiving['all_components_match'] or all(
            m['component_id'] != prior['open_component_id']
            or m['reference_region'] != center
            for m in receiving['matches']
        ):
            return dict(
                result,
                status='unresolved_full_hull_correspondence',
                receiving=receiving,
            )
        result.update(bounds_protocol_sha256=BOUNDS_PROTOCOL, receiving=receiving)
    regional = _case_limit(
        source,
        prior,
        ref['cuts'][0],
        {},
        methods=(),
        record_hops=True,
        bound_crossing=bound_crossing,
    )
    if regional['status'] == 'unresolved_split_carriers':
        measures = _score_open(
            source, box, base, dict(prior, supports=supports), ref['cuts'][0]
        )['scores']
    else:
        extent = _regional_reference(regional)
        measures = {}
        for name, ids in supports.items():
            v = _extent(
                extent.compare(ids, support_key=regional['result_key'] + '/regions')
            )
            measures[name] = dict(
                status='measured', error=v.pop('symmetric_difference'), **v
            )
    endpoint_targets: dict[float, list[int]] = defaultdict(list)
    for i in refined['targets']:
        r = coarse['regions'][str(i)]['competing'][1]
        endpoint_targets[r].append(i)
    by_radius = {c['probe_nm']: c for c in coarse['cuts']}
    endpoints = [
        check_endpoint(source, box, prior, by_radius[r], ids)
        for r, ids in sorted(endpoint_targets.items())
    ]
    candidate = _comparison(measures['baseline'], measures['refined'])
    if supports['baseline'] == supports['refined']:
        candidate = dict(outcome='same_support', error_change_nm3=['0', '0'])
    endpoints_agree = all(
        e['status'] == 'checked' and all(t['agrees'] for t in e['targets'].values())
        for e in endpoints
    )
    connected = refined['connected_groups'] == [refined['selected']]
    passed = candidate['outcome'] == 'reduced' and connected and endpoints_agree
    return dict(
        result,
        regional_limit=regional,
        scores=measures,
        comparison=candidate,
        endpoints=endpoints,
        added=refined['added'],
        connected=connected,
        transfer_passed=passed,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--score-reference', type=Path)
    parser.add_argument('--bound-crossing', action='store_true')
    args = parser.parse_args()
    _write(
        args.output,
        evaluate(args.score_reference, bound_crossing=args.bound_crossing)
        if args.score_reference
        else reference(),
    )
