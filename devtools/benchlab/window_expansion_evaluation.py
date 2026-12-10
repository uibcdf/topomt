"""Check the widened passages against all atoms and score the frozen supports."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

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
from devtools.benchlab.window_expansion import INPUT, PROTOCOL, config, model
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest

PREDICTIONS = 'a6d98b3b2e14d58da333fb325956589cee4b787620412e2517a332de602a4e95'


def _lateral_routes(state: str) -> dict:
    cfg = config()
    h = Fraction(cfg['spacing_nm'])
    offset = h * Fraction(cfg['lateral_witness_offset_lattice'])
    radius = cfg['probe_radii_nm'][0]
    base = straight_model('long_arm', radius)
    source = model(state, radius)
    old_atoms = {a.center: a for a in base.atoms}
    routes = {}
    for x, y, z in cfg['reduced_sites_lattice'][state]:
        side = 'north' if y > 0 else 'south'
        original = old_atoms[point((x * h, y * h, z * h))]
        witness = point((x * h, offset if y > 0 else -offset, 0))
        routes[side] = _squared(witness, original.center) < (
            original.radius + base.probe
        ) ** 2 and segment_is_free(source, point((x * h, 0, 0)), witness)
    return routes


def reference() -> dict:
    """Certify the whole hull, fixed central box and positive exterior growth."""
    _read('window_expansion_predictions_v1.json.gz', PREDICTIONS)
    cfg = config()
    straight = _read('neck_reference_v1.json.gz', cfg['straight_reference_sha256'])
    base_record = straight['states']['long_arm']['cuts'][0]
    base = straight_model('long_arm', cfg['probe_radii_nm'][0])
    box, tips, windows = landmarks('long_arm', base)
    if base_record['hull']['model_sha256'] != base.digest:
        raise ValueError(
            'The registered straight reference must use the exact parent model'
        )
    old_lo, old_hi = map(Fraction, base_record['hull']['volume_nm3'])
    budget = VolumeRequest(absolute_nm3=Fraction(cfg['absolute_volume_width_nm3']))
    states = {}
    for state in cfg['reduced_sites_lattice']:
        cuts = []
        for i, radius in enumerate(cfg['probe_radii_nm']):
            source = model(state, radius)
            hull = _measure(source, tips, budget if i == 0 else None)
            central = _measure(replace(source, domain=box), windows, budget)
            cuts.append(dict(probe_nm=radius, hull=hull, central=central))
        opened = cuts[0]
        lo, hi = map(Fraction, opened['hull']['volume_nm3'])
        routes = _lateral_routes(state)
        common = changed_balls_clear_box(
            base, model(state, cfg['probe_radii_nm'][0]), box
        )
        states[state] = dict(
            cuts=cuts,
            open_chamber_equals_straight=common,
            exterior_growth_nm3=_bounds(lo - old_hi, hi - old_lo),
            four_distinct_open_mouths_and_windows=_four_distinct(opened['hull'])
            and _four_distinct(opened['central']),
            new_lateral_routes=routes,
            closed_central_boundaries=[
                cut['central']['openings'] == 0 for cut in cuts[1:]
            ],
        )
    return dict(
        schema='topomt.benchlab.window-expansion.reference/1',
        unit='nm**3',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        predictions_sha256=PREDICTIONS,
        straight_reference_sha256=cfg['straight_reference_sha256'],
        states=states,
    )


def evaluate(reference_file: Path) -> dict:
    """Compare frozen whole supports and individual ties to the certified chamber."""
    predicted = _read('window_expansion_predictions_v1.json.gz', PREDICTIONS)
    raw = reference_file.read_bytes()
    refs = json.loads(gzip.decompress(raw))
    if (
        refs['input_sha256'],
        refs['protocol_sha256'],
        refs['predictions_sha256'],
        refs['straight_reference_sha256'],
    ) != (INPUT, PROTOCOL, PREDICTIONS, config()['straight_reference_sha256']):
        raise ValueError('The reference does not match the registered experiment')
    if refs['states'].keys() != predicted['states'].keys():
        raise ValueError('The reference needs both registered treatments')
    radius = config()['probe_radii_nm'][0]
    straight = native_data(straight_model('long_arm', radius), backend='python')
    parent_graph = _carrier_graph(straight.dfn.region_graph)
    states = {}
    for state, p in predicted['states'].items():
        ref = refs['states'][state]
        source = model(state, p['cuts'][0]['probe_nm'])
        box, _, _ = landmarks('long_arm', source)
        data = native_data(source, backend='python')
        if data.dfn.parameters['result_key'] != p['cuts'][0]['result_key']:
            raise ValueError('Different open graph used for scoring')
        graph = _carrier_graph(data.dfn.region_graph)
        comparable = parent_graph['status'] == graph['status'] == 'measured'
        row = dict(
            status=p['status'],
            checks=_component_checks(source, box, p, ref, data),
            open_unweighted_graph_matches_straight=graph == parent_graph
            if comparable
            else None,
            open_unweighted_graph_sha256=graph.get('sha256'),
        )
        physical_control = (
            ref['open_chamber_equals_straight']['certified']
            and Fraction(ref['exterior_growth_nm3'][0]) > 0
            and ref['four_distinct_open_mouths_and_windows']
            and all(ref['new_lateral_routes'].values())
            and all(ref['closed_central_boundaries'])
        )
        if p['status'] == 'selected':
            if physical_control:
                row.update(_score_open(source, box, data, p, ref['cuts'][0]))
            else:
                row['status'] = 'unqualified_reference_geometry'
        states[state] = row
    return dict(
        schema='topomt.benchlab.window-expansion.scores/1',
        unit='nm**3',
        predictions_sha256=PREDICTIONS,
        reference_sha256=sha256(raw).hexdigest(),
        straight_unweighted_graph_sha256=parent_graph.get('sha256'),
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
