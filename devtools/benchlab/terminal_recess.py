"""Check entrance position and recess size on strict SciPy/Qhull captures."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from typing import Literal
from unittest.mock import patch

from devtools.benchlab import larger_terminal_reference as large
from devtools.benchlab import lateral_reference as lateral
from devtools.benchlab import terminal_reference as ref
from devtools.benchlab import trench_approach
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.corridor_path import measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.trench_recess import PROBES, approaches, fixture
from devtools.benchlab.well_collar import _bounds, _overlap, build_network
from devtools.benchlab.well_volume_partition import _verified_bounds
from devtools.benchlab.wet_feature_baseline import _incidence
from devtools.reference_validator.verify.context import CheckedTopology
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery, region_graph
from topomt.dfnd.api import _topography_from_dfnd_result

GEOMETRY = {'terminal': ref, 'lateral': lateral, large.NAME: large}
NORMALS = {'terminal': (1, 0, 0), 'lateral': (0, 1, 0), large.NAME: (1, 0, 0)}
DIGESTS = {
    F(12, 128): '497e30639c7b593c13142a8fea681319338013ab450e8b80100318a141d06300',
    F(14, 128): '0c98230b66291630b14e9d9a25b734a08951aede06c9375cb2b21549fa38fbe0',
    F(16, 128): '46907eaf0c6d5c46f95e706e3236839b6767742fec847dba703a4833f617e971',
    F(17, 128): '06bb47dde949521adb762342484ba4162a2e14820ba8f66300368e30de927e71',
}


LATERAL_DIGESTS = {
    F(12, 128): '6937c159943bd0745b830c3124431736d8545d20dbb9a12008d45fd5bc1e623f',
    F(14, 128): '360d8d12969feacb5addd56e02b17fda75c2e879e6a56e0965eb297c5d40bd35',
    F(16, 128): '7a4aff872f9c692e03a184a5d3f200e33a067d97e8aa10b4f7f01ee1ddfa708d',
    F(17, 128): '18e9e6855a25239def16f64a88f6461bc35892f65958670454e5344ddfdf3beb',
}


LARGER_DIGESTS = {
    F(12, 128): '3800953539b08c143b0cdcdc1fa6dbe4b780444efbd310fcf97c33b95dbcba02',
    F(14, 128): 'cf781b61b7d5095eb0bbf29850bfaa96bf7ed81b9ed827cdbcd70f8d5cd469f9',
    F(16, 128): 'd0607bac7e5eb368312b4d798c3b47b52e7d91739385123b9a789444cbf0224a',
    F(17, 128): 'ba24b6c6d6bce7621fae4613c49f2d50fc64c47113a5bb1f8c294de2509eda16',
}


def receipt(probe: F, *, case: str = 'terminal') -> dict:
    """Read the paired replay bound to this radius and independent reference."""
    if probe not in PROBES or case not in GEOMETRY:
        raise ValueError('Unregistered entrance or probe')
    digests = {
        'terminal': DIGESTS,
        'lateral': LATERAL_DIGESTS,
        large.NAME: LARGER_DIGESTS,
    }[case]
    row = _read(ref.CASE / f'{case}_{128 * probe}_v1.json.gz', digests[probe])
    if (
        row['reference_sha256'] != GEOMETRY[case].DIGESTS[probe]
        or row['schema'] != f'topomt.benchlab.{case}-recess/1'
        or F(row['probe_nm']) != probe
        or row['backends'] != ['python', 'rust']
    ):
        raise ValueError('Replay and reference belong to different runs')
    return row


def _nm(xyz):
    return puw.quantity(list(xyz), 'nm')


def _wall_areas(atoms):
    areas = {}
    for i, atom in atoms.items():
        pair = _bounds(atom['wall']['interval'], 'nm**2')
        if atom['wall']['status'] != 'bounded' or pair[0] <= 0:
            raise ArithmeticError('Unresolved curved wall')
        areas[str(i)] = list(map(str, pair))
    return areas


def _inventory(topo, full, assignment, expected, key):
    balance = topo.get_center_volume_balance()
    if balance['result_key'] != key or not _overlap(
        _verified_bounds(balance['fit']), full['volume_nm3']
    ):
        raise ArithmeticError('The measured fit volume differs from the reference')
    volumes = {r['id']: r['volume_nm3'] for r in full['components']}
    result = {}
    for cid, row in balance['components'].items():
        (label,) = {assignment['regions'][str(r)] for r in row['region_ids']}
        fid = row['feature_id']
        value = _verified_bounds(row)
        if (
            label in result
            or fid is None
            or not _overlap(value, volumes[label])
            or bool(row['opening_ids']) != bool(full['incidence'][label])
        ):
            raise ArithmeticError('A parent differs from its independent region')
        areas = topo.get_feature_wall_areas(fid)
        atoms = sorted(areas['atoms'])
        if areas['result_key'] != key or atoms != sorted(expected[label]):
            raise ArithmeticError(f'Unexpected wall atoms for {label}')
        result[label] = dict(
            component_id=cid,
            feature_id=fid,
            opening_ids=row['opening_ids'],
            walls_nm2=_wall_areas(areas['atoms']),
            volume_nm3=list(map(str, value)),
        )
    if result.keys() != volumes.keys():
        raise ArithmeticError('Incomplete region inventory')
    return result


def _locations(topo, full, parents, key, mouth, probe, backend, points):
    positions = {}
    for name, p in points.items():
        report = topo.get_probe_access_profile(_nm(p), backend=backend)
        (s,) = report['samples']
        loc = full['locations'][name]
        owner = parents.get(loc['region'], {})
        opened = owner.get('opening_ids', [])
        fit = (
            'free'
            if loc['free']
            else 'contact'
            if name in ('neck', 'left_neck', 'right_neck') and probe == ref.H / 2
            else 'overlap'
        )
        access = 'excluded' if not owner else 'open' if opened else 'enclosed'
        if (
            tuple(map(F, report['position_nm'])) != p
            or not s['from_capture']
            or s['result_key'] != key
            or report['hull'] != ('boundary' if loc['opening'] else 'interior')
            or (s['fit'], s['access']) != (fit, access)
            or s['component_id'] != owner.get('component_id')
            or s['feature_id'] != owner.get('feature_id')
            or list(s['openings'] or {}) != opened
            or any(s['openings'][oid]['mouth_id'] != mouth for oid in opened)
        ):
            raise ArithmeticError(f'Inconsistent probe profile at {name}')
        positions[name] = dict(
            xyz_nm=list(map(str, p)),
            feature_id=s['feature_id'],
            fit=fit,
            access=access,
            hull=report['hull'],
        )
    return positions


def _query_routes(topo, model, fid, oid, key, points, case):
    paths = dict(course=[points[k] for k in ('west', 'middle', 'east')])
    names = ('right_approach', 'left_approach') if case == 'paired' else ('approach',)
    paths.update(zip(names, approaches(case), strict=True))
    for k in ('west', 'middle', 'east'):
        paths['exit_' + k] = [points[k], points['exit_' + k]]
    routes = {}
    for name, path in paths.items():
        expected = measure(model, path)
        row = topo.get_feature_route_clearance(
            fid, puw.quantity([list(p) for p in path], 'nm')
        )
        if (
            row['result_key'] != key
            or row['route_nm'] != expected['points_nm']
            or (row['status'] == 'measured') != expected['clear']
        ):
            raise ArithmeticError(f'Unexpected route along {name}')
        if expected['clear'] and (
            row['endpoint_opening_ids']
            != [[], [oid] if name.startswith('exit_') else []]
            or not _overlap(
                _bounds(row['capacity_interval'], 'nm'), expected['capacity_nm']
            )
        ):
            raise ArithmeticError(f'Capacity or exit changed along {name}')
        routes[name] = dict(
            status=row['status'],
            reason=row['reason'],
            capacity_nm=expected['capacity_nm'],
        )
    return routes


def _approach_checks(topo, model, case, fid, key):
    paths = trench_approach.routes(case, model.probe)
    rows = {}
    for name, (path, clear) in paths.items():
        expected = measure(model, path)
        row = topo.get_feature_route_clearance(
            fid, puw.quantity([list(p) for p in path], 'nm')
        )
        decision = ('measured', None) if clear else ('unavailable', 'blocked_route')
        if (
            clear != expected['clear']
            or (row['status'], row['reason']) != decision
            or row['result_key'] != key
            or row['route_nm'] != expected['points_nm']
            or row['endpoint_opening_ids'] != [[], []]
            or not _overlap(
                _bounds(row['capacity_interval'], 'nm'), expected['capacity_nm']
            )
        ):
            raise ArithmeticError(f'Unexpected {case} approach at {name}')
        atoms = sorted(
            {i for p in row['limiting_positions'] for i in p['atom_indices']}
        )
        if clear and atoms != expected['atoms']:
            raise ArithmeticError('The limiting atoms changed on the approach')
        rows[name] = dict(
            status=row['status'],
            reason=row['reason'],
            points_nm=row['route_nm'],
            capacity_nm=expected['capacity_nm'],
            limiting_atoms=atoms,
        )
    return rows


def _terminal_control(probe, backend):
    baseline = receipt(probe)
    other = fixture('terminal', probe)
    end, raw = _capture(other, backend)
    if _state(end, raw) != baseline['state']:
        raise ArithmeticError('The terminal control changed')
    return baseline, other, end, raw


def _compare_approaches(topo, model, fid, key, backend):
    baseline, other, end, raw = _terminal_control(model.probe, backend)
    state, records = baseline['state'], end.to_records()
    terminal = _approach_checks(
        end,
        other,
        'terminal',
        baseline['positions']['middle']['feature_id'],
        state['result_key'],
    )
    if state != _state(end, raw) or records != end.to_records():
        raise ArithmeticError('A route changed the terminal control')
    return dict(
        terminal=terminal, lateral=_approach_checks(topo, model, 'lateral', fid, key)
    )


def _stations(topo, model, key, locations, positions, backend):
    """Check each center in the same coordinate frame on both independent boxes."""
    rows = {}
    for name in ('old_center', 'recess'):
        p = large.positions()[name]
        d2 = large.distance2(model, p)
        r = ref.H / 2
        fit = (
            'free'
            if d2 > (r + model.probe) ** 2
            else 'contact'
            if d2 == (r + model.probe) ** 2
            else 'overlap'
        )
        region = locations[name]['region']
        owner = 'middle' if region == locations['middle']['region'] else 'recess'
        fid = positions[owner]['feature_id'] if region is not None else None
        access = positions[owner]['access'] if region is not None else 'excluded'
        report = topo.get_probe_access_profile(_nm(p), backend=backend)
        (sample,) = report['samples']
        lo, hi = _bounds(report['fit_limit_interval'], 'nm')
        if (
            tuple(map(F, report['position_nm'])) != p
            or sample['result_key'] != key
            or not sample['from_capture']
            or (sample['feature_id'], sample['access'], sample['fit'])
            != (fid, access, fit)
            or not 0 < lo <= hi
            or not (lo + r) ** 2 <= d2 <= (hi + r) ** 2
            or hi - lo > F(1, 10**12)
        ):
            raise ArithmeticError(f'Unexpected fit or access at {name}')
        rows[name] = dict(
            fit_limit_nm=[str(lo), str(hi)], fit=fit, access=access, feature_id=fid
        )
    return rows


def _compare_size(topo, model, saved, positions, key, backend):
    baseline, other, end, raw = _terminal_control(model.probe, backend)
    records = end.to_records()
    small = _stations(
        end,
        other,
        baseline['state']['result_key'],
        saved['original']['locations'],
        baseline['positions'],
        backend,
    )
    if baseline['state'] != _state(end, raw) or records != end.to_records():
        raise ArithmeticError('A profile changed the terminal control')
    big = _stations(topo, model, key, saved['full']['locations'], positions, backend)
    return {'terminal': small, large.NAME: big}


def entrance(cut: dict, oid: int) -> dict:
    """Require a single patch separating the entire recess from the original exit."""
    selected = cut['selected_portal']
    if cut['status'] != 'separating' or set(cut['portals']) != {selected}:
        raise ArithmeticError('Unexpected bypass or extra gate')
    portal = cut['portals'][selected]
    a, b = portal['part_ids']
    parts = cut['parts']
    if (
        a == b
        or set(parts) != {a, b}
        or parts[a]['side'] != 'negative'
        or parts[b]['side'] != 'positive'
        or parts[a]['opening_ids'] != [oid]
        or parts[b]['opening_ids']
        or cut['remaining_components']
        != [dict(part_ids=[a], opening_ids=[oid]), dict(part_ids=[b], opening_ids=[])]
    ):
        raise ArithmeticError('The original opening must remain on the course alone')
    return portal


def _slab(topo, cut, model, side, ids, backend, normal, points):
    axis = next(i for i, d in enumerate(normal) if d)
    x = F(cut['position_nm'][axis])
    front = side == 'course'
    start, stop = model.domain.lower[axis], model.domain.upper[axis]
    if normal[axis] < 0:
        start, stop = stop, start
    limits = (start, x) if front else (x, stop)
    station = points['middle' if front else 'recess']
    return _slab_walls(
        topo,
        cut['feature_id'],
        cut['result_key'],
        station,
        normal,
        limits,
        ids,
        backend,
    )


def _slab_walls(topo, fid, key, station, normal, limits, ids, backend):
    # Limits are signed Cartesian coordinates even on the reflected arm.
    slab = topo.get_feature_section_access(
        fid,
        _nm(station),
        normal,
        slab_limits=tuple(_nm([x * abs(d) for d in normal]) for x in limits),
        include_boundary=True,
        backend=backend,
    )
    if (
        slab['result_key'] != key
        or len(slab['pieces']) != 1
        or slab['status'] != ('reaches_hull' if ids else 'no_hull_access')
        or sorted(slab['pieces'][slab['selected_piece_id']]['openings']) != ids
    ):
        raise ArithmeticError('Slab and blocked section disagree on escape')
    return _wall_areas(slab['boundary']['wall']['atoms'])


def _open_section(
    topo, cut, expected, model, name, oid, whole, backend, geometry, normal, points
):
    portal = entrance(cut, oid)
    area = _bounds(portal['area_interval'], 'nm**2')
    exact = geometry.area(model.probe, name)
    if (
        portal['area_status'] != 'bounded'
        or area[0] <= 0
        or max(area[0], exact.lower) > min(area[1], exact.upper)
    ):
        raise ArithmeticError('The portal area differs from the four-arc bound')
    parts = {}
    total = _pair(whole['volume_nm3'])
    distal = _pair(expected['distal']['volume_nm3'])
    bounds = {'course': (total[0] - distal[1], total[1] - distal[0]), 'recess': distal}
    for side, part_id in zip(('course', 'recess'), portal['part_ids'], strict=True):
        part = cut['parts'][part_id]
        volume = _bounds(part['volume_interval'], 'nm**3')
        lo, hi = bounds[side]
        if max(lo, volume[0]) > min(hi, volume[1]) or volume[1] - volume[0] > F(
            1, 10**12
        ):
            raise ArithmeticError(f'The {side} volume misses its independent interval')
        walls = _slab(
            topo, cut, model, side, part['opening_ids'], backend, normal, points
        )
        if sorted(map(int, walls)) != expected['wall_atoms'][side]:
            raise ArithmeticError(f'The {side} slab lost its wall support')
        parts[side] = dict(
            opening_ids=part['opening_ids'],
            volume_nm3=list(map(str, volume)),
            walls_nm2=walls,
        )
    for i, original in whole['walls_nm2'].items():
        a, b = [_pair(p['walls_nm2'].get(i, ['0', '0'])) for p in parts.values()]
        if not _overlap((a[0] + b[0], a[1] + b[1]), original):
            raise ArithmeticError(f'Clipped wall areas do not cover atom {i}')
    return dict(status=cut['status'], parts=parts, area_nm2=list(map(str, area)))


def _pair(bounds):
    return F(bounds[0]), F(bounds[1])


def _capture(model, backend):
    network = build_network(model)
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=float(model.probe),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        min_size=0,
        backend=backend,
        workers=1,
    )
    topo = _topography_from_dfnd_result(None, network, raw)
    _check_model(getattr(topo, 'dfnd'), model)
    return topo, raw


def _measure_section(
    topo, model, name, expected, front, key, backend, geometry, normal, points
):
    gate = points[name]
    cut = topo.get_feature_section_partition(
        front['feature_id'],
        _nm(gate),
        normal,
        include_volumes=True,
        include_portal_area=True,
    )
    if cut['result_key'] != key or tuple(map(F, cut['position_nm'])) != gate:
        raise ArithmeticError('The section changed capture or position')
    if 'distal' in expected:
        (oid,) = front['opening_ids']
        return _open_section(
            topo,
            cut,
            expected,
            model,
            name,
            oid,
            front,
            backend,
            geometry,
            normal,
            points,
        )
    if (
        cut['status'] != 'unavailable'
        or cut['portals']
        or geometry.area(model.probe, name).upper
    ):
        raise ArithmeticError('The closed plane still admits passage')
    return dict(status=cut['status'], reason=cut['reason'])


def _registered_capture(model, saved, checked, backend, points, supports):
    topo, raw = _capture(model, backend)
    data = getattr(topo, 'dfnd')
    graph = data.dfn.region_graph
    assignment: dict = {}
    witnesses = _incidence(graph, checked, assignment=assignment)
    _check_public(topo, graph)
    state, before = _state(topo, raw), topo.to_records()
    key = state['result_key']
    full = saved['full']
    loc = full['locations']
    expected: dict[str, set[int]] = {}
    for anchor, atoms in supports.items():
        expected.setdefault(loc[anchor]['region'], set()).update(atoms)
    parents = _inventory(topo, full, assignment, expected, key)
    front = parents[loc['middle']['region']]
    fid = front['feature_id']
    (oid,) = front['opening_ids']
    (mouth,) = [getattr(f, 'feature_id') for f in topo.children_of(fid)]
    positions = _locations(
        topo, full, parents, key, mouth, model.probe, backend, points
    )
    row = dict(
        probe_nm=str(model.probe),
        witnesses=witnesses,
        state=state,
        parents=parents,
        opening=oid,
        mouth=mouth,
        families={f.feature_id: f.feature_type for f in topo.values()},
        positions=positions,
    )
    return topo, raw, before, front, row


def _observe(model, saved, checked, backend, case):
    geometry = GEOMETRY[case]
    points = geometry.positions()
    walls = saved['slices']['neck']['wall_atoms']
    topo, raw, before, front, row = _registered_capture(
        model,
        saved,
        checked,
        backend,
        points,
        dict(middle=walls['course'], recess=walls['recess']),
    )
    key, fid = row['state']['result_key'], front['feature_id']
    routes = _query_routes(topo, model, fid, row['opening'], key, points, case)
    extra = {}
    if case == 'lateral' and model.probe in PROBES[:2]:
        extra['approaches'] = _compare_approaches(topo, model, fid, key, backend)
    if case == large.NAME:
        extra['stations'] = _compare_size(
            topo, model, saved, row['positions'], key, backend
        )
        if model.probe in PROBES[:2]:
            extra['straight_and_turning'] = _approach_checks(
                topo, model, case, fid, key
            )
    slices = {}
    for name, expected_cut in saved['slices'].items():
        slices[name] = _measure_section(
            topo,
            model,
            name,
            expected_cut,
            front,
            key,
            backend,
            geometry,
            NORMALS[case],
            points,
        )
    if before != topo.to_records() or row['state'] != _state(topo, raw):
        raise ArithmeticError('A measurement changed the source')
    return dict(
        **row,
        reference_sha256=geometry.DIGESTS[model.probe],
        routes=routes,
        slices=slices,
        **extra,
    )


def observe(
    probe: F,
    backend: Literal['python', 'rust'],
    library: Path | None = None,
    *,
    case: str = 'terminal',
) -> dict:
    """Check an individual capture and all measurements against the held geometry."""
    if not __debug__ or (backend == 'rust') != (library is not None):
        raise ValueError('Use assertions and supply a library only for Rust')
    if case not in GEOMETRY:
        raise ValueError('Unregistered entrance')
    model = fixture(case, probe)
    saved = GEOMETRY[case].read(probe)
    checked = CheckedTopology(model, saved['proof'])
    if checked.result['certificate_sha256'] != saved['full']['topology_sha256']:
        raise ArithmeticError('Unexpected entrance topology certificate')
    extension = _load_extension(library) if library is not None else None
    with patch.object(
        region_graph, '_load_installed_extension', return_value=extension
    ):
        return _observe(model, saved, checked, backend, case)


def study(probe: F, library: Path, *, case: str = 'terminal') -> dict:
    """Compare two independent captures on the fixed mesh inputs."""
    py = observe(probe, 'python', case=case)
    native = observe(probe, 'rust', library, case=case)
    if py != native:
        raise ArithmeticError(f'Strict backends disagree on the {case} recess')
    return dict(
        schema=f'topomt.benchlab.{case}-recess/1',
        backends=['python', 'rust'],
        rust_sha256=sha256(library.read_bytes()).hexdigest(),
        **py,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe_nm', type=F, choices=PROBES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path, required=True)
    parser.add_argument('--case', choices=tuple(GEOMETRY), default='terminal')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study(args.probe_nm, args.rust_library, case=args.case))
