"""Compare connected section and slab access with independent hull geometry."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
from time import perf_counter
from typing import Literal

from devtools.benchlab import local_exit_reference as local
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.lattice_lanes import LANES
from devtools.benchlab.local_exit_study import _opening_at, _receive
from devtools.benchlab.motif_qualification import _capture
from devtools.benchlab.public_section_exits import LOCAL_REFERENCE, LOCAL_SHA, _snapshot
from devtools.benchlab.route_escape_study import inputs
from devtools.benchlab.simple_cubic_lattice import model_at
from devtools.benchlab.wall_rays import along, hull_distance
from devtools.reference_validator.model import Box, decode_point, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor

PROTOCOL = local.ROOT / 'devguide/DFND/connected_section_access_protocol.md'
PROTOCOL_SHA = '879837c8adb3795c9d2f5491a7a9c45e6b4cbd0aec75f34b30917db648d4228d'
ROUTE_REFERENCE = (
    local.ROOT / 'devguide/evidence/dfnd_route_escape_v1/four_arm_crossing.json.gz'
)
ROUTE_SHA = '455e7686b450d1f7bace17dd4e62cbaf8b8e8c03fc14180ccd1e1ab8d4c2ebe5'


def _quantity(p):
    return puw.quantity(list(p), 'nm')


def _opening(topo, p, backend):
    return _opening_at(locate_anchor(topo.dfnd, _quantity(p), backend=backend))


def _read(topo, parent, position, normal, backend, limits=None):
    before = _snapshot(topo)
    start = perf_counter()
    result = topo.get_feature_section_access(
        parent.feature_id,
        _quantity(position),
        normal,
        backend=backend,
        slab_limits=tuple(_quantity(p) for p in limits) if limits else None,
    )
    print(
        f'{parent.feature_id} {position} {limits} query={perf_counter() - start:.4f}s',
        flush=True,
    )
    if result['unassigned_piece_count'] or any(
        r['unresolved_hull_points'] for r in result['pieces'].values()
    ):
        raise ArithmeticError(
            'The selected control contains an unresolved native owner'
        )
    if _snapshot(topo) != before:
        raise ArithmeticError(
            'The optional window changed native support or public features'
        )
    for key in ('scientific_attribution', 'source_attribution'):
        result.pop(key, None)  # Runtime credits depend on the backend.
    return dict(result, state=before)


def _compare_slab(model, topo, row, lo, hi, backend):
    """Independently enumerate the slab and map real hull nodes to original IDs."""
    centers = {a.center for a in model.atoms}
    lower, upper = zip(*[(min(axis), max(axis)) for axis in zip(*centers, strict=True)])
    original = Box(point(lower), point(upper))
    if not set(original.vertices) <= centers:
        raise ValueError(
            'Expected the axis-aligned hull of the registered slab control'
        )
    domain = Box((lo, *original.lower[1:]), (hi, *original.upper[1:]))
    clipped = replace(model, domain=domain)
    start = perf_counter()
    proof = topology_certificate(clipped)
    checker = CheckedTopology(clipped, proof)
    checked = checker.result
    anchors = {
        str(i): point(list(map(F, part['witness_nm'])))
        for i, part in row['pieces'].items()
    }
    locations = checker.query_anchors(anchors=anchors, pairs=[])['locations']
    owners = {i: a['region_id'] for i, a in locations.items()}
    regions = {r['region_id']: r for r in checked['regions']}
    if set(owners.values()) != regions.keys() or len(owners) != len(regions):
        raise ArithmeticError('The checked slab pieces and native pieces differ')
    vertices = [decode_point(p) for p in checked['nodes']]
    for i, region in owners.items():
        points = [vertices[j] for j in regions[region]['node_ids']]
        original_hull = [
            p
            for p in points
            if any(
                x in (a, b)
                for x, a, b in zip(p, original.lower, original.upper, strict=True)
            )
        ]
        expected = {_opening(topo, p, backend) for p in original_hull}
        caps = [
            name
            for name, x in (('lower', lo), ('upper', hi))
            if any(p[0] == x for p in points)
        ]
        found = row['pieces'][int(i)]
        if found['openings'].keys() != expected or found['caps_reached'] != caps:
            raise ArithmeticError(
                'The original hull and cap incidence of the slab differ'
            )
    print(f'independent slab replay={perf_counter() - start:.4f}s', flush=True)
    row['reference'] = dict(
        model_sha256=clipped.digest,
        topology_sha256=record_digest(proof),
        native_to_reference_piece=owners,
    )
    return row


def _crossing(backend):
    import gzip

    model, tips, _ = inputs('four_arm_crossing')
    topo, _, (parent,), _ = _capture(model, backend)
    names = {n: _opening(topo, p, backend) for n, p in tips.items()}
    saved = json.loads(
        gzip.decompress(local._checked_bytes(ROUTE_REFERENCE, ROUTE_SHA))
    )
    if model.digest != saved['model_sha256'] or names != saved['openings']:
        raise ArithmeticError(
            'The independently checked crossing archive has different support'
        )
    axis = (1, 0, 0)
    cases = {}
    for x in (F('.032'), F('.04')):
        p = (x, F(0), F(0))
        saved_row = next(
            r for r in saved['rows'] if r['position_nm'] == list(map(str, p))
        )
        row = _read(topo, parent, p, axis, backend)
        openings = row['pieces'][row['selected_piece_id']]['openings']
        if openings.keys() != set(saved_row['reachable']) or saved_row['frame']:
            raise ArithmeticError(
                'The planar reach result differs from the checked route archive'
            )
        row['reference'] = dict(
            route_archive_sha256=ROUTE_SHA, sampled_rays=saved_row['frame']
        )
        cases[f'plane_{x}'] = row

    station = (F('.04'), F(0), F(0))
    for lower in (F('.039'), F('.030')):
        upper = F('.050')
        limits = ((lower, F(0), F(0)), (upper, F(0), F(0)))
        row = _read(topo, parent, station, axis, backend, limits=limits)
        cases[f'slab_{lower}'] = _compare_slab(model, topo, row, lower, upper, backend)
        expected = {names['north'], names['south']} if lower < F('.032') else set()
        if row['pieces'][row['selected_piece_id']]['openings'].keys() != expected:
            raise ArithmeticError(
                'The narrow and wide crossing slabs lost their distinction'
            )
        if expected:
            offset = (F('.032'), F(0), F(0))
            turn = (offset[0], offset[1], F('.02'))
            paths = {}
            for name in ('north', 'south'):
                exit_point = (turn[0], tips[name][1], turn[2])
                path = (station, offset, turn, exit_point)
                if not all(segment_is_free(model, a, b) for a, b in pairwise(path)) or (
                    _opening(topo, exit_point, backend) != names[name]
                ):
                    raise ArithmeticError(
                        'The registered turn failed its independent segment test'
                    )
                paths[name] = [list(map(str, p)) for p in path]
            row['checked_paths_nm'] = paths
    return dict(model_sha256=model.digest, cases=cases)


def _lattice(backend):
    model = model_at(3)
    topo, _, (parent,), _ = _capture(model, backend)
    cases = {}
    for index, count, exits in ((5, 4, 0), (6, 4, 0), (7, 1, 16)):
        h = F(index, 32)
        station = (F(0), *LANES['++'])
        limits = ((-h, F(0), F(0)), (h, F(0), F(0)))
        row = _read(topo, parent, station, (1, 0, 0), backend, limits=limits)
        selected = row['pieces'][row['selected_piece_id']]
        if len(row['pieces']) != count or len(selected['openings']) != exits:
            raise ArithmeticError('The slab failed the checked lattice transition')
        cases[str(h)] = _compare_slab(model, topo, row, -h, h, backend)
    return dict(model_sha256=model.digest, cases=cases)


def _wall_controls(backend):
    reference = json.loads(local._checked_bytes(LOCAL_REFERENCE, LOCAL_SHA))
    cases = {}
    for case in (local.TUBE, local.GROOVE):
        tube = case == local.TUBE
        topo, _, model = _receive(case, 1.4, backend, local.model_for(case, 1.4))
        (parent,) = [p for p in topo.values() if p.feature_type != 'mouth']
        path = local.tube_path(model) if tube else []
        station = local.station_positions(case, path)[3]
        normal = (0, 0, 1) if tube else (1, 0, 0)
        row = _read(topo, parent, station, normal, backend)
        saved = next(v for v in reference['cases'][case] if v['probe_A'] == 1.4)
        if saved['local_exits'][3] != (not tube):
            raise ArithmeticError('The independent tube/groove control changed')
        if tube:
            expected = set()
        else:
            vertical = (0, 0, 1)
            end = along(station, vertical, hull_distance(model, station, vertical))
            if not segment_is_free(model, station, end):
                raise ArithmeticError('The groove lost its independent upward path')
            expected = {_opening(topo, end, backend)}
        if row['pieces'][row['selected_piece_id']]['openings'].keys() != expected:
            raise ArithmeticError('The local wall control differs from its reference')
        row['reference'] = dict(local_exit_reference_sha256=LOCAL_SHA)
        cases[case] = dict(model_sha256=model.digest, section=row)
    return cases


def replay(backend: Literal['python', 'rust']) -> dict:
    """Read the frozen panel and reconstruct its independent slab references."""
    local._checked_bytes(PROTOCOL, PROTOCOL_SHA)
    return dict(
        schema='topomt.benchlab.connected-section-access/1',
        protocol_sha256=PROTOCOL_SHA,
        crossing=_crossing(backend),
        lattice=_lattice(backend),
        wall_controls=_wall_controls(backend),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use an unused output path')
    _write(args.output, replay(args.backend))
