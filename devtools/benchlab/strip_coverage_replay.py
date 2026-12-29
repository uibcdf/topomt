"""Compare measured strips with a strict parent, its mouth and two planar cuts."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path
from unittest.mock import patch

from devtools.benchlab import strip_coverage_reference as ref
from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.well_collar import _bounds, build_network
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery, region_graph
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.api import _topography_from_dfnd_result

REFERENCE = 'b35223ab6a08b58fe598614dfafec8abacf016dca44a5a06b061cff5ce4445e2'
REPLAYS = {
    'wide': '7ca54fc9839737f906e155f78c2e6ba45f0e6bb3c9d68c5ab81dafc811a83758',
    'narrow': '0f30929158e5b285105a712831fdc6f903de43cf66fc2fd4aaeb58a823d5559e',
    'compact': 'c97e839c689652e51228551bd71b18e4ae84a2ac82397b6b1695fe5923da872b',
}


def checked(pair: tuple, expected: list[str]) -> list[str]:
    """Check the public precision and overlap with a separate lattice enclosure."""
    a, b = map(F, pair)
    c, d = map(F, expected)
    if min(a, c) <= 0 or max(a, c) > min(b, d) or b - a > F(1, 10**12):
        raise ArithmeticError(f'Unexpected interval {pair} for {expected}')
    return [str(a), str(b)]


def ordered_parts(report: dict, opening: int) -> list[dict]:
    """Identify sectors by side and incidence, independently of their sizes."""
    parts, portals = report['parts'], report['portals']
    rows = report['remaining_components']
    if (
        report['status'] != 'separating'
        or len(rows) != 3
        or len(parts) != 3
        or len(portals) != 2
        or set(report['blocked_portals']) != set(portals)
    ):
        raise ArithmeticError('The two full cuts must separate three parts')
    sectors = {tuple(p['sector']): i for i, p in parts.items()}
    keys = [(-1, -1), (1, -1), (1, 1)]
    if set(sectors) != set(keys):
        raise ArithmeticError('The parts do not cover the three expected sectors')
    ids = [sectors[k] for k in keys]
    by_plane = {p['plane_id']: i for i, p in portals.items()}
    if set(by_plane) != {0, 1}:
        raise ArithmeticError('Each plane needs its own portal')
    for i, key in by_plane.items():
        if set(portals[key]['part_ids']) != set(ids[i : i + 2]):
            raise ArithmeticError('The portal connects the wrong sectors')
    ordered = []
    for i, part in enumerate(ids):
        match = [r for r in rows if r['part_ids'] == [part]]
        boundary = {by_plane[j] for j in (i - 1, i) if j in by_plane}
        if (
            len(match) != 1
            or match[0]['opening_ids'] != [opening]
            or set(match[0]['boundary_portal_ids']) != boundary
        ):
            raise ArithmeticError('Changed exterior or internal incidence')
        ordered.append(match[0])
    return ordered


def _partition(topo, fid, opening, half, expected, total):
    sections = [
        (puw.quantity([sign * half, F(0), 3 * ref.P], 'nm'), (1, 0, 0))
        for sign in (-1, 1)
    ]
    report = topo.get_feature_joint_partition(fid, sections, include_volumes=True)
    parts = ordered_parts(report, opening)
    if [F(row['offset_nm']) for row in report['planes']] != [-half, half]:
        raise ArithmeticError('The original end planes moved')
    volumes = [
        checked(_bounds(row['volume_interval'], 'nm**3'), expected[field])
        for row, field in zip(parts, ('each_end', 'slab', 'each_end'), strict=True)
    ]
    left, _, right = volumes
    checked(tuple(map(F, left)), right)
    sums = tuple(sum(map(F, v)) for v in zip(*volumes, strict=True))
    if max(sums[0], F(total[0])) > min(sums[1], F(total[1])):
        raise ArithmeticError('The three volumes do not recover the original parent')
    return dict(
        volumes_nm3=volumes,
        opening_ids=[p['opening_ids'] for p in parts],
        partition_key=report['partition_key'],
    )


def _ownership(data, component, oid, case, backend):
    for pair in case['end_witnesses_nm']:
        for position, hull in zip(pair, (False, True), strict=True):
            anchor = locate_anchor(
                data, puw.quantity(list(map(F, position)), 'nm'), backend=backend
            )
            if (
                anchor['fit'] != 'free'
                or anchor['component_id'] != component['id']
                or list(anchor['anchor_nm']) != position
                or (hull and _opening(data.dfn.region_graph, anchor) != oid)
            ):
                raise ArithmeticError('An end witness has lost its original owner')


def read_cut(network, model, source: dict, expected: dict, backend: str) -> dict:
    """Read one fixed geometry and preserve the original observation."""
    if (
        not __debug__
        or model.digest != source['model_sha256']
        or model.digest != expected['model_sha256']
    ):
        raise ValueError('Need checked assertions and unchanged models')
    query = DFNDQuery(
        probe_radius=float(model.probe),
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
    )
    raw = network.get_topography(query=query, backend=backend, workers=1, min_size=0)
    topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    graph = data.dfn.region_graph
    state, records = _state(topo, raw), topo.to_records()
    if (
        _check_public(topo, graph) != {'pocket': 1, 'mouth': 1}
        or state['result_key'] != source['result_key']
    ):
        raise ArithmeticError('The original strict result changed')
    (component,) = graph['components']
    (oid,) = component['opening_ids']
    fid = source['strict_parent']
    profile = topo.get_feature_depth_profile(fid)
    mouth = profile['openings'][oid]['mouth_id']
    if mouth != source['mouth'] or set(profile['openings']) != {oid}:
        raise ArithmeticError('The registered mouth does not own the original opening')
    _ownership(data, component, oid, expected, backend)
    areas = topo.get_feature_opening_areas(fid)
    if set(areas['openings']) != {oid}:
        raise ArithmeticError('Changed aperture in area measurement')
    area = checked(
        _bounds(areas['interval'], 'nm**2'), expected['opening_nm2']['total']
    )
    checked(_bounds(areas['openings'][oid]['interval'], 'nm**2'), area)
    volume = topo.get_feature_center_volume(fid)
    total = checked(
        _bounds(volume['interval'], 'nm**3'), expected['volume_nm3']['total']
    )
    half = F(expected['half_lengths_nm'][0])
    parts = _partition(topo, fid, oid, half, expected['volume_nm3']['original'], total)
    if state != _state(topo, raw) or records != topo.to_records():
        raise ArithmeticError('A measurement changed the captured parent or graphs')
    return dict(
        graph={k: state[k] for k in ('result_key', 'wet_key', 'dry_key')},
        dry_cells=len(state['dry_cells']),
        model_sha256=model.digest,
        probe_nm=str(model.probe),
        parent=fid,
        mouth=mouth,
        opening_id=oid,
        opening_nm2=area,
        volume_nm3=total,
        original=parts,
    )


def evaluate(name: str, library: Path) -> dict:
    """Check the Python and Rust backends on each of the two fixed cuts."""
    frozen = _read(ref.ROOT / 'strip_coverage_reference_v1.json.gz', REFERENCE)
    if (
        frozen['protocol_sha256'] != ref.PROTOCOL
        or frozen['source_sha256'] != ref.SOURCE
    ):
        raise ValueError('Incompatible reference')
    source = ref.inputs()[name]
    native = _load_extension(library)
    base = controls.fixture(name)[0]
    network = build_network(base)
    results = []
    for r, obs, row in zip(controls.PROBES, source, frozen['cases'][name], strict=True):
        model = replace(base, probe=r)
        captures = []
        for backend, ext in (('python', None), ('rust', native)):
            with patch.object(
                region_graph, '_load_installed_extension', return_value=ext
            ):
                captures.append(read_cut(network, model, obs, row, backend))
            print(name, float(r), backend, 'checked', flush=True)
        if captures[0] != captures[1]:
            raise ArithmeticError(f'Different strict backend results on {name} at {r}')
        results.append(captures[0])
    return dict(
        schema='topomt.benchlab.strip-coverage-replay/1',
        reference_sha256=REFERENCE,
        matched_backends=['python', 'rust'],
        case=name,
        cuts=results,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--case', choices=ref.CASES, required=True)
    parser.add_argument('--rust-library', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, evaluate(args.case, args.rust_library))
