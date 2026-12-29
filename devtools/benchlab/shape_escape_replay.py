"""Compare strict captures with independent escape bounds and complete void counts."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from devtools.benchlab import shape_escape_reference as ref
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.corridor_path import measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.well_collar import _bounds, build_network
from devtools.reference_validator.model import Model
from devtools.reference_validator.verify._interval import _sqrt
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery, region_graph
from topomt.dfnd.api import _topography_from_dfnd_result

REFERENCE = 'e9d1568ac36dd81b632c61961824a44bc088d1d76e280443384029605db124fc'
FOLLOWUP = '457ebdd8a3b851c0167bf0279c5fbae58067effa4d1ab573afb1d3e9ffbc6430'
RADII = (*ref.RADII, F(0.475))
REPLAYS = {
    'stepped_floor': 'b620c6d22dd05f7ac1d66c57c8d4fcb787c7bf8dbb71503f302caf672214580d',
    'transition': 'dc41f5b050df363aaff48826d9d5aad9913c404069066f9fcd04aab9a2af0b48',
}


def references() -> dict:
    """Require the recorded protocols and all-atom predictions."""
    protocol = ref.ROOT / 'shape_voids_protocol.md'
    evidence = _read(ref.ROOT / 'shape_escape_reference_v1.json.gz', REFERENCE)
    if (
        sha256(protocol.read_bytes()).hexdigest() != FOLLOWUP
        or evidence != ref.reference()
    ):
        raise ValueError('Control, protocol or independent reference changed')
    return evidence['cases']


def _capacity(values, squared):
    lower, upper = _bounds(values, 'nm')
    root = _sqrt(F(squared), 96)
    if not (
        lower <= root.lower - ref.R <= root.upper - ref.R <= upper
        and upper - lower <= F(1, 10**12)
    ):
        raise ArithmeticError('Capacity interval misses the geometric limit')
    return [str(lower), str(upper)]


def _point(topo, position, expected, backend):
    report = topo.get_probe_access_profile(
        puw.quantity(list(map(F, position)), 'nm'), backend=backend
    )
    (sample,) = report['samples']
    free = expected != 'excluded'
    if (
        report['position_nm'] != position
        or report['hull'] != 'interior'
        or report['result_key'] != topo.dfnd.dfn.parameters['result_key']
        or not sample['from_capture']
        or sample['access'] != expected
        or (sample['fit'] == 'free') != free
        or (sample['feature_id'] is not None) != free
        or bool(sample['openings']) != (expected == 'open')
    ):
        raise ArithmeticError(
            f'Unexpected access at {position}, expected {expected}, got {sample["access"]}'
        )
    return report, sample


def _route(topo, model, sample, path, squared):
    xyz = [tuple(map(F, p)) for p in path]
    reference = measure(model, xyz)
    route = topo.get_feature_route_clearance(
        sample['feature_id'], puw.quantity(xyz, 'nm')
    )
    if (
        route['status'] != 'measured'
        or route['route_nm'] != path
        or route['endpoint_opening_ids'] != [[], list(sample['openings'])]
        or not reference['clear']
    ):
        raise ArithmeticError('The route no longer reaches the original mouth')
    limits = sorted(
        {a for loc in route['limiting_positions'] for a in loc['atom_indices']}
    )
    capacity = _capacity(route['capacity_interval'], squared)
    lo, hi = map(F, reference['capacity_nm'])
    if limits != reference['atoms'] or not F(capacity[0]) <= lo <= hi <= F(capacity[1]):
        raise ArithmeticError('The segment oracle and route disagree')
    return dict(capacity_nm=capacity, limiting_atoms=limits)


def _reading(topo, model, row, radius, backend):
    report, sample = _point(topo, row['point_nm'], ref.access(row, radius), backend)
    reading = dict(
        feature_id=sample['feature_id'],
        component_id=sample['component_id'],
        feature_type=sample['feature_type'],
        access=sample['access'],
        fit=sample['fit'],
        mouths=[o['mouth_id'] for o in (sample['openings'] or {}).values()],
        fit_limit_nm=_capacity(report['fit_limit_interval'], row['fit2']),
    )
    if radius == ref.BASE:
        a = row['point_nm']
        direct = [a, [a[0], a[1], str(ref.H)]]
        reading['vertical'] = _route(topo, model, sample, direct, row['vertical2'])
        reading['escape'] = _route(topo, model, sample, row['exit_nm'], row['escape2'])
    return reading


def check_inventory(centers: list, owners: list, registered: set) -> None:
    """Require one distinct public owner per center and no extra void."""
    if (
        len(owners) != len(centers)
        or len(set(owners)) != len(centers)
        or set(owners) != registered
    ):
        raise ArithmeticError(
            'The void inventory has no bijection with the free centers'
        )


def _inventory(topo, model, radius, points, backend):
    centers = ref.void_centers(model, radius)
    records = {}
    owners = []
    for p in centers:
        xyz = list(map(str, p))
        _, sample = _point(topo, xyz, 'enclosed', backend)
        owner = sample['feature_id']
        owners.append(owner)
        records[owner] = dict(
            center_nm=xyz,
            component_id=sample['component_id'],
            component_key=sample['component_key'],
        )
    check_inventory(centers, owners, set(topo.keys()))
    if radius == ref.TEST:
        for i in range(1, 5):
            name = f'mid-{i}'
            owner = points[name]['feature_id']
            center = records[owner]['center_nm']
            if tuple(map(F, center)) != (
                (i - F(1, 2)) * ref.P,
                F(0),
                ref.H - ref.P / 2,
            ):
                raise ArithmeticError('A midpoint was assigned to a different column')
            for sign in ('+', '-'):
                if points[f'{name}/{sign}5']['feature_id'] != owner:
                    raise ArithmeticError('The neighboring free position changed void')
    return records


def capture(source: Model, network, expected: dict, radius: F, backend: str) -> dict:
    """Read all anchors at one radius, reusing one strict capture for all of them."""
    if source.digest != expected['model_sha256']:
        raise ValueError('Unexpected atomic source')
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=float(radius),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        min_size=0,
        workers=1,
        backend=backend,
    )
    topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    _check_model(data, replace(source, probe=radius))
    families = dict(_check_public(topo, data.dfn.region_graph))
    state, features = _state(topo, raw), topo.to_records()
    if radius == ref.BASE and (
        state['result_key'] != expected['result_key']
        or families != {'pocket': 1, 'mouth': 1}
    ):
        raise ArithmeticError('The saved course lost its original capture geometry')
    points = {
        name: _reading(topo, source, row, radius, backend)
        for name, row in expected['anchors'].items()
        if '/' not in name or radius == ref.TEST
    }
    voids = {}
    if radius >= ref.TEST:
        if set(families) - {'void'}:
            raise ArithmeticError('Unexpected family behind a fully sealed hull')
        voids = _inventory(topo, source, radius, points, backend)
    if state != _state(topo, raw) or features != topo.to_records():
        raise ArithmeticError('Reading the anchors changed the graphs or features')
    return dict(
        probe_nm=str(radius),
        families=families,
        points=points,
        voids=voids,
        graph={key: state[key] for key in ('result_key', 'wet_key', 'dry_key')},
        dry_cells=len(state['dry_cells']),
    )


def evaluate(name: str, library: Path) -> dict:
    """Match public and raw records through all cuts for one system."""
    expected = references()[name]
    model = ref.controls.fixture(name)[0]
    network = build_network(model)
    extension = _load_extension(library)
    rows = []
    for radius in RADII:
        results = []
        for backend, provider in (('python', None), ('rust', extension)):
            with patch.object(
                region_graph, '_load_installed_extension', return_value=provider
            ):
                results.append(capture(model, network, expected, radius, backend))
        if results[0] != results[1]:
            raise ArithmeticError(f'Different backends at {radius} nm')
        rows.append(results[0])
        print(name, float(radius), results[0]['families'], flush=True)
    return dict(
        schema='topomt.benchlab.shape-escape/1',
        case=name,
        model_sha256=model.digest,
        reference_sha256=REFERENCE,
        followup_sha256=FOLLOWUP,
        matched_backends=['python', 'rust'],
        cuts=rows,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument(
        '--case', choices=('stepped_floor', 'transition'), required=True
    )
    parser.add_argument('--rust-library', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, evaluate(args.case, args.rust_library))
