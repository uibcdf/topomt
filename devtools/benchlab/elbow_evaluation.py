"""Check bent-arm controls independently and score the frozen chamber votes."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab.chamber_lineage_evaluation import _read, _sum_bounds
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.four_window_chamber_study import _agree, _score_bands
from devtools.benchlab.four_window_elbows import INPUT, PROTOCOL, config, model
from devtools.benchlab.neck_control_scores import _component_checks
from devtools.benchlab.probe_access_volumes import native_data
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest

PREDICTIONS = 'b11c432b05e4e19048d2f2b372f1353079f63a850604e1f621e68d15f7b4fd95'


def landmarks(state: str) -> tuple[Box, dict, dict]:
    """Place the three straight axes, bent path, and four inner window centers."""
    cfg = config()
    h = Fraction(cfg['spacing_nm'])
    x, y, _ = cfg['half_grid']
    a, b, c = cfg['central_half_grid']
    bend = cfg['east_elbows_lattice'][state][0]
    origin = point((0, 0, 0))
    box = Box(point((-a * h, -b * h, -c * h)), point((a * h, b * h, c * h)))
    paths = {
        'west': [origin, point((-x * h, 0, 0))],
        'south': [origin, point((0, -y * h, 0))],
        'north': [origin, point((0, y * h, 0))],
        'turned': [
            origin,
            point((bend * h, 0, 0)),
            point((bend * h, h * cfg['turned_outlet_y_lattice'], 0)),
        ],
    }
    necks = {
        'center': origin,
        'west': point((-a * h, 0, 0)),
        'east': point((a * h, 0, 0)),
        'north': point((0, b * h, 0)),
        'south': point((0, -b * h, 0)),
    }
    return box, paths, necks


def paths_are_free(source: Model, paths: dict) -> dict:
    """Check strict clearance from every expanded atom along every leg."""
    return {
        k: all(segment_is_free(source, p, q) for p, q in pairwise(route))
        for k, route in paths.items()
    }


def _four_distinct(cut):
    locations = cut['locations']
    openings = [v['opening'] for k, v in locations.items() if k != 'center']
    return (
        cut['regions'] == 1
        and cut['openings'] == len(openings) == 4
        and None not in openings
        and len(set(openings)) == 4
        and all(
            v['free'] and v['region'] == locations['center']['region']
            for v in locations.values()
        )
    )


def reference() -> dict:
    """Check the hull, individual apertures and bounded central volume for every cut."""
    _read('elbow_predictions_v1.json.gz', PREDICTIONS)
    cfg = config()
    budget = VolumeRequest(absolute_nm3=Fraction(cfg['absolute_volume_width_nm3']))
    states = {}
    for state in cfg['east_elbows_lattice']:
        box, paths, necks = landmarks(state)
        tips = {'center': necks['center'], **{k: v[-1] for k, v in paths.items()}}
        cuts = []
        for i, radius in enumerate(cfg['probe_radii_nm']):
            source = model(state, radius)
            hull = _measure(source, tips, budget if i == 0 else None)
            central = _measure(replace(source, domain=box), necks, budget)
            paths_free = paths_are_free(source, paths)
            cuts.append(
                dict(probe_nm=radius, hull=hull, central=central, paths_free=paths_free)
            )
        first = cuts[0]
        states[state] = dict(
            cuts=cuts,
            four_open_paths=all(first['paths_free'].values())
            and _four_distinct(first['hull'])
            and _four_distinct(first['central']),
            closed_central_boundaries=[c['central']['openings'] == 0 for c in cuts[1:]],
        )
    return dict(
        schema='topomt.benchlab.four-window-elbow.reference/1',
        unit='nm**3',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        predictions_sha256=PREDICTIONS,
        states=states,
    )


def location(score: dict) -> str:
    """Locate nonzero accessible volume relative to the independently bounded chamber."""
    if score['status'] != 'measured':
        return 'unresolved'
    inner_lo, inner_hi = map(Fraction, score['captured'])
    outer_lo, outer_hi = map(Fraction, score['excess'])
    if inner_lo > 0 and outer_lo > 0:
        return 'mixed'
    if outer_hi == 0 and inner_lo > 0:
        return 'central'
    if inner_hi == 0 and outer_lo > 0:
        return 'arm'
    return 'unresolved'


def changed_balls_clear_box(a: Model, b: Model, box: Box) -> dict:
    """Certify equal accessible sets when every changed expanded ball misses the box."""
    if a.probe != b.probe or a.domain != b.domain:
        raise ValueError('The two controls require the same probe and hull')
    changed = set(a.atoms) ^ set(b.atoms)
    distances = {
        atom: sum(
            max(lo - x, x - hi, Fraction()) ** 2
            for x, lo, hi in zip(atom.center, box.lower, box.upper, strict=True)
        )
        for atom in changed
    }
    return dict(
        changed_atoms=len(changed),
        min_distance_squared_nm2=str(min(distances.values())) if distances else None,
        certified=all(
            d > (atom.radius + a.probe) ** 2 for atom, d in distances.items()
        ),
    )


def _score_open(source, box, data, predicted, cut):
    graph = data.dfn.region_graph
    ties = predicted['lineage']['selection']['ties']
    selections = {k: dict(zones=[ids]) for k, ids in predicted['supports'].items()}
    selections['ties'] = dict(zones=[[i] for i in ties])
    selections['whole'] = dict(zones=[[n['id'] for n in graph['nodes']]])
    _score_bands(
        source,
        graph,
        [dict(selections=selections)],
        box,
        data.dfn.parameters['result_key'] + '/tetrahedra',
        cut['central'],
    )
    whole = selections.pop('whole')['scores'][0]
    if not _agree(
        _sum_bounds([whole['captured'], whole['excess']]), cut['hull']['volume_nm3']
    ):
        raise ValueError(
            'The wet carriers do not recover the independently checked hull volume'
        )
    regions = {}
    cells = {c['tetrahedron_id']: sorted(c['atom_indices']) for c in graph['cells']}
    owners = {n['id']: n['tetrahedron_id'] for n in graph['nodes']}
    for i, value in zip(ties, selections.pop('ties')['scores'], strict=True):
        vote = predicted['votes']['relative'][str(i)]
        regions[i] = dict(
            source_atom_ids=cells[owners[i]],
            relative_vote=vote,
            equal_vote=vote['central'] == vote['arm'],
            location=location(value),
            score=value,
        )
    scores = {k: row['scores'][0] for k, row in selections.items()}
    for score in scores.values():
        if score['status'] == 'measured':
            score['error'] = _sum_bounds([score['missed'], score['excess']])
    return dict(scores=scores, ties=regions)


def evaluate(reference_file: Path) -> dict:
    """Reveal each scored region against the reference after checking its identities."""
    predicted = _read('elbow_predictions_v1.json.gz', PREDICTIONS)
    raw = reference_file.read_bytes()
    refs = json.loads(gzip.decompress(raw))
    if (refs['input_sha256'], refs['protocol_sha256'], refs['predictions_sha256']) != (
        INPUT,
        PROTOCOL,
        PREDICTIONS,
    ):
        raise ValueError(
            'The elbow reference does not match its frozen graph predictions'
        )
    states = {}
    for state, p in predicted['states'].items():
        ref = refs['states'][state]
        source = model(state, p['cuts'][0]['probe_nm'])
        box, _, _ = landmarks(state)
        data = native_data(source, backend='python')
        if data.dfn.parameters['result_key'] != p['cuts'][0]['result_key']:
            raise ValueError('Different open graph used for scoring')
        row = dict(
            status=p['status'], checks=_component_checks(source, box, p, ref, data)
        )
        if p['status'] == 'selected':
            if ref['four_open_paths'] and all(ref['closed_central_boundaries']):
                row.update(_score_open(source, box, data, p, ref['cuts'][0]))
            else:
                row['status'] = 'unqualified_reference_geometry'
        states[state] = row
    radius = config()['probe_radii_nm'][0]
    near_box, _, _ = landmarks('near_elbow')
    if near_box != landmarks('far_elbow')[0]:
        raise ValueError('The registered chamber boxes must coincide')
    return dict(
        schema='topomt.benchlab.four-window-elbow.scores/1',
        unit='nm**3',
        predictions_sha256=PREDICTIONS,
        reference_sha256=sha256(raw).hexdigest(),
        common_open_chamber=changed_balls_clear_box(
            model('near_elbow', radius), model('far_elbow', radius), near_box
        ),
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
