"""Replay the registered section-exit panel against independent finite geometry."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
from time import perf_counter
from typing import Literal

from devtools.benchlab import chamber_closure_order as offset
from devtools.benchlab import local_exit_reference as ref
from devtools.benchlab.chamber_radius_boundaries import wide_window_model
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_exit_study import _opening_at, _receive
from devtools.benchlab.motif_qualification import _capture, _state
from devtools.benchlab.route_escape_study import inputs
from devtools.benchlab.simple_cubic_lattice import _side, model_at
from devtools.benchlab.wall_rays import along, hull_distance
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.identity import _digest

PROTOCOL = ref.ROOT / 'devguide/DFND/public_section_exits_protocol.md'
LOCAL_REFERENCE = ref.ARTIFACTS / 'reference.json'
OFFSET_REFERENCE = offset.CASE / 'offset_reference_v1.json.gz'
PROTOCOL_SHA = '3f9893216ab7cf49b6e8de77ecbe2c453b7b7e8478d39fa8b927b30ff2206a2d'
LOCAL_SHA = '974d05a0ddf6dfcdc0027b4b1f88e75a61b3fe4b891537795deab4346e9fce32'
OFFSET_SHA = '3fb1711b5bc8afd9dd36a0a33b22055d007933fc3f45a089f174e75dffc40670'
ORIGIN = (F(0), F(0), F(0))


def _snapshot(topo):
    banks = [b.raw_record for b in topo.dfnd.dfn.components.dry]
    return dict(
        **_state(topo, {'dry': banks}),
        dry_interfaces_key=_digest('dry_interfaces', topo.dfnd.raw['dry_interfaces']),
        registry_key=_digest('registry', topo.to_records()),
    )


def _location(topo, p, backend):
    return locate_anchor(topo.dfnd, puw.quantity(list(p), 'nm'), backend=backend)


def _cast(topo, parent, model, sections, sides, backend):
    before = _snapshot(topo)
    start = perf_counter()
    result = topo.get_feature_section_exits(
        parent.feature_id,
        [(puw.quantity(list(p), 'nm'), n) for p, n in sections],
        terminal_sides=sides,
        backend=backend,
    )
    duration = perf_counter() - start
    start = perf_counter()
    if _snapshot(topo) != before:
        raise ArithmeticError(
            'The optional query changed the original support or catalogue'
        )
    for station in result['stations']:
        if len(station['rays']) != 4:
            raise ArithmeticError('A station lost its parent on the declared support')
        p = tuple(map(F, station['position_nm']))
        for ray in station['rays']:
            d = tuple(ray['direction'])
            end = along(p, d, hull_distance(model, p, d))
            expected = 'clear' if segment_is_free(model, p, end) else 'blocked'
            if end != tuple(map(F, ray['hull_point_nm'])) or ray['status'] != expected:
                raise ArithmeticError(
                    f'Ray geometry or crossing ownership differs at {p}, {d}'
                )
    # Retain compact rows and reproducible opening membership. Runtime credits
    # are available on the public result and can depend on the clipping backend.
    kept = {
        k: result[k]
        for k in (
            'feature_id',
            'feature_type',
            'component_id',
            'component_key',
            'result_key',
            'mesh_key',
            'probe_radius_nm',
            'terminal_sides',
            'terminal_passage',
            'stations',
        )
    }
    kept['opening_count'] = len(result['openings'])
    kept['registered_mouth_count'] = sum(
        v['mouth_id'] is not None for v in result['openings'].values()
    )
    kept['state'] = before
    kept['model_sha256'] = model.digest
    print(
        parent.feature_type,
        len(sections),
        f'query={duration:.4f}s independent_replay={perf_counter() - start:.4f}s',
        flush=True,
    )
    return kept


def _local(case, backend, reference):
    radius = 1.4 if case in (ref.TUBE, ref.GROOVE) else 0.4
    original = ref.model_for(case, radius)
    topo, _, model = _receive(case, radius, backend, original)
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    depth = topo.get_feature_depth_profile(parent.feature_id)
    if case in (ref.TUBE, ref.GROOVE):
        tube = case == ref.TUBE
        path = ref.tube_path(model) if tube else []
        sections = [
            (p, (0, 0, 1) if tube else (1, 0, 0))
            for p in ref.station_positions(case, path)
        ]
        sides = (
            [
                depth['openings'][_opening_at(_location(topo, tip, backend))][
                    'patch_ids'
                ]
                for tip in (path[0], path[-1])
            ]
            if tube
            else None
        )
        row = _cast(topo, parent, model, sections, sides, backend)
        reference_row = next(
            r for r in reference['cases'][case] if r['probe_A'] == radius
        )
        if (
            reference_row['local_exits'] != [not tube] * 7
            or [s['status'] for s in row['stations']]
            != ['unresolved' if tube else 'exit_witnessed'] * 7
        ):
            raise ArithmeticError(
                'The tube or groove no longer matches the frozen panel'
            )
        row['continuous_reference'] = (
            'covered_tube_band' if tube else 'open_groove_strip'
        )
        return row

    center = (F('-0.1'),) * 3
    lattice_steps = [
        ((ref.nm(-2.75), ref.nm(y), ref.nm(-2.75)), (0, 1, 0))
        for y in (-7.25, -5.75, -5.4)
    ]
    deepest = lattice_steps[-1][0]
    directions = ((1, 0, 0), (0, 0, 1))
    incidence = []
    for d in directions:
        end = along(deepest, d, hull_distance(model, deepest, d))
        hit = _location(topo, end, backend)
        opening = _opening_at(hit)
        patches = depth['openings'][opening]['patch_ids']
        incidence.append((opening, sorted(set(hit['patch_ids']).intersection(patches))))
    if incidence[0][0] != incidence[1][0]:
        raise ArithmeticError('The two positive directions must use the same opening')
    row = _cast(
        topo,
        parent,
        model,
        [(center, (0, 1, 0)), *lattice_steps],
        [patches for _, patches in incidence],
        backend,
    )
    deepest_rays = row['stations'][-1]['rays']
    terminal = {
        r['terminal_role']: r['opening_ids']
        for r in deepest_rays
        if r['terminal_role'] in ('terminal_a', 'terminal_b')
    }
    if terminal != {k: [incidence[0][0]] for k in ('terminal_a', 'terminal_b')}:
        raise ArithmeticError(
            'A shared opening lost its two independently selected sides'
        )
    if [s['status'] for s in row['stations'][1:4]] != [
        'unresolved',
        'exit_witnessed',
        'exit_witnessed',
    ]:
        raise ArithmeticError('The fixed entrance and interior stations were changed')
    row['shared_terminal_opening'] = incidence[0][0]
    return row


def _cube_edge(backend):
    model = model_at(1)
    topo, _, (parent,), _ = _capture(model, backend)
    graph = topo.dfnd.dfn.region_graph
    sides = [_side(graph, model, axis, F(1, 2)) for axis in (0, 2)]
    row = _cast(topo, parent, model, [((F(1, 4),) * 3, (1, 0, -1))], sides, backend)
    diagonal = next(
        r for r in row['stations'][0]['rays'] if r['direction'] == [1, 0, 1]
    )
    if (
        diagonal['status'] != 'clear'
        or diagonal['terminal_role'] != 'ambiguous'
        or len(diagonal['opening_ids']) != 1
        or not all(set(side).intersection(diagonal['patch_ids']) for side in sides)
    ):
        raise ArithmeticError('The free hull edge must retain both terminal roles')
    return row


def _crossing(backend):
    model, tips, _ = inputs('four_arm_crossing')
    topo, _, (parent,), _ = _capture(model, backend)
    depth = topo.get_feature_depth_profile(parent.feature_id)
    names = {n: _opening_at(_location(topo, p, backend)) for n, p in tips.items()}
    results = {}
    for terminals, normal, branches in (
        (('west', 'east'), (1, 0, 0), ('north', 'south')),
        (('south', 'north'), (0, 1, 0), ('west', 'east')),
    ):
        sides = [depth['openings'][names[n]]['patch_ids'] for n in terminals]
        row = _cast(topo, parent, model, [(ORIGIN, normal)], sides, backend)
        found = {
            oid
            for r in row['stations'][0]['rays']
            if r['terminal_role'] == 'other'
            for oid in r['opening_ids']
        }
        if found != {names[n] for n in branches}:
            raise ArithmeticError(
                'Changing the terminal pair lost the expected branch exits'
            )
        results['-'.join(terminals)] = row
    return results


def _offset(backend):
    cfg = offset._config()
    receipt = json.loads(
        gzip.decompress(ref._checked_bytes(OFFSET_REFERENCE, OFFSET_SHA))
    )
    way = (F(cfg['east_window_nm']), F(cfg['cardinal_y_shift_nm']), F(0))
    span = tuple(map(F, receipt['native']['witness_positions_nm']['span_1']))
    rows = {}
    for name, source in (
        ('original', wide_window_model()),
        ('shifted', offset.offset_model()),
    ):
        model = replace(source, probe=F(cfg['lateral_probe_nm']))
        topo, _, parents, _ = _capture(model, backend)
        hit = _location(topo, ORIGIN, backend)
        parent = next(
            f for f in parents if f.component_id == f'WET-{hit["component_id"]}'
        )
        row = _cast(topo, parent, model, [(ORIGIN, (0, 1, 0))], None, backend)
        row['straight_to_span'] = segment_is_free(model, ORIGIN, span)
        row['via_shifted_aperture_to_span'] = all(
            segment_is_free(model, a, b) for a, b in pairwise((ORIGIN, way, span))
        )
        if name == 'shifted' and (
            model.digest != receipt['native']['cuts']['lateral']['model_sha256']
            or row['straight_to_span'] != receipt['lateral_axis_free']
            or row['via_shifted_aperture_to_span']
            != receipt['lateral_shifted_path_free']
        ):
            raise ArithmeticError(
                'The held-out shifted path differs from its frozen reference'
            )
        rows[name] = row
    return rows


def replay(backend: Literal['python', 'rust']) -> dict:
    """Verify exact sampled evidence, containment and immutable registries."""
    ref._checked_bytes(PROTOCOL, PROTOCOL_SHA)
    reference = json.loads(ref._checked_bytes(LOCAL_REFERENCE, LOCAL_SHA))
    rows = {}
    for case in ref.CASES:
        start = perf_counter()
        rows[case] = _local(case, backend, reference)
        print(case, f'total={perf_counter() - start:.3f}s', flush=True)
    rows['four_arm_crossing'] = _crossing(backend)
    rows['complete_lattice_edge'] = _cube_edge(backend)
    rows['shifted_aperture'] = _offset(backend)
    return dict(
        schema='topomt.benchlab.public-section-exits/1',
        protocol_sha256=PROTOCOL_SHA,
        local_reference_sha256=LOCAL_SHA,
        offset_reference_sha256=OFFSET_SHA,
        cases=rows,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use an unused output path')
    _write(args.output, replay(args.backend))
