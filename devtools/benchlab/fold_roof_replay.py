"""Read the reserved fold and roof positions through two strict DFND backends."""

import argparse
from dataclasses import asdict, replace
from fractions import Fraction as F
from pathlib import Path
from typing import Literal
from unittest.mock import patch

from devtools.benchlab import fold_roof_reference as ref
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.corridor_path import measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.shape_escape_reference import access
from devtools.benchlab.shape_escape_replay import _capacity, _point
from devtools.benchlab.well_collar import build_network
from devtools.reference_validator.model import Model
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery, region_graph
from topomt.dfnd.api import _topography_from_dfnd_result

REFERENCE = '43fa5b22a518530170f462b6ece3e09ab890bb69e5f34c1d97f055c64327c49a'
Backend = Literal['python', 'rust']


def reference_cases() -> dict:
    """Recheck geometric certificates before reading a strict parent."""
    saved = _read(ref.ROOT / 'fold_roof_reference_v1.json.gz', REFERENCE)
    if saved != ref.reference():
        raise ValueError('Original positions or independent escape reference changed')
    parents = _read(ref.ROOT / 'parent_shape_observations_v1.json.gz', ref.OBSERVATIONS)
    cases = saved['cases']
    for parent in parents['cases']:
        if parent['case'] in cases:
            cases[parent['case']]['supports'] = {
                parent[k + '_id']: parent[k + '_support'] for k in ('parent', 'mouth')
            }
    return cases


def _check_binding(topo, expected):
    if topo.dfnd.dfn.parameters['result_key'] != expected['result_key']:
        raise ArithmeticError('Different original capture')
    for name, support in expected.get('supports', {}).items():
        live = asdict(topo.get_feature_spatial_support(name))
        occurrence = live['context'].pop('source_id')
        if occurrence != topo.input_context.source_id or live != support:
            raise ArithmeticError('Different parent or mouth support')


def _path(topo, model, reading, path, limit2, *, exit_path=False):
    xyz = [tuple(map(F, p)) for p in path]
    measured = measure(model, xyz)
    report = topo.get_feature_route_clearance(
        reading['feature_id'], puw.quantity(xyz, 'nm')
    )
    if (
        report['result_key'] != topo.dfnd.dfn.parameters['result_key']
        or report['component_key'] != reading['component_key']
        or report['route_nm'] != path
    ):
        raise ArithmeticError('Changed route or carrier')
    if measured['clear'] != (F(limit2) > (model.probe + ref.R) ** 2):
        raise ArithmeticError('Reference segment and squared distance disagree')
    if not measured['clear']:
        if report['status'] != 'unavailable' or report['reason'] != 'blocked_route':
            raise ArithmeticError('Expected a blocked route')
        return dict(status='blocked_route')
    if report['status'] != 'measured':
        raise ArithmeticError('Strict DFND did not recover a clear path')
    entry, end = report['endpoint_opening_ids']
    if (
        entry
        or (exit_path and (len(end) != 1 or end[0] not in reading['openings']))
        or (not exit_path and end)
    ):
        raise ArithmeticError('Unexpected opening at a route endpoint')
    atoms = sorted(
        {i for hit in report['limiting_positions'] for i in hit['atom_indices']}
    )
    bound = _capacity(report['capacity_interval'], limit2)
    lo, hi = map(F, measured['capacity_nm'])
    if atoms != measured['atoms'] or not F(bound[0]) <= lo <= hi <= F(bound[1]):
        raise ArithmeticError('Different route limits or limiting atoms')
    return dict(
        status='measured', exit_ids=end, capacity_nm=bound, limiting_atoms=atoms
    )


def _read_anchor(topo, model, anchor, backend):
    report, sample = _point(
        topo, anchor['point_nm'], access(anchor, model.probe), backend
    )
    openings = sample['openings'] or {}
    result = dict(
        feature_id=sample['feature_id'],
        feature_type=sample['feature_type'],
        component_key=sample['component_key'],
        access=sample['access'],
        fit=sample['fit'],
        openings=list(openings),
        mouths=[v['mouth_id'] for v in openings.values()],
        fit_limit_nm=_capacity(report['fit_limit_interval'], anchor['fit2']),
    )
    if sample['access'] == 'open':
        result['exit'] = _path(
            topo, model, result, anchor['exit_nm'], anchor['escape2'], exit_path=True
        )
        if not set(anchor['atoms']) <= set(result['exit']['limiting_atoms']):
            raise ArithmeticError(
                'The limiting atoms at the start of the exit were lost'
            )
    return result


def read_cut(
    source: Model, network, expected: dict, radius: F, backend: Backend
) -> dict:
    """Compare anchors and whole paths with a fresh cut at the requested radius."""
    if source.digest != expected['model_sha256']:
        raise ValueError('Expected the original atomic model')
    model = replace(source, probe=radius)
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
    _check_model(data, model)
    families = dict(_check_public(topo, data.dfn.region_graph))
    state, records = _state(topo, raw), topo.to_records()
    if radius == source.probe:
        _check_binding(topo, expected)
    readings = {
        k: _read_anchor(topo, model, a, backend) for k, a in expected['anchors'].items()
    }
    if radius == source.probe:
        for row in readings.values():
            if (
                row['feature_id'] != expected['parent']
                or row['mouths'] != [expected['mouth']]
                or row['exit']['exit_ids'] != [expected['opening']]
            ):
                raise ArithmeticError('A path lost its original parent or mouth')
    paths = {}
    if 'left' in readings:
        left, right = readings['left'], readings['right']
        if left['access'] == right['access'] == 'open':
            if (
                left['component_key'] != right['component_key']
                or left['feature_id'] != right['feature_id']
            ):
                raise ArithmeticError('Clear internal bypass has two owners')
            for key in ('chord', 'bypass'):
                record = expected[key]
                paths[key] = _path(
                    topo, model, left, record['path_nm'], record['limit2']
                )
    elif 'screen' in expected and readings['station']['access'] == 'open':
        route = expected['vertical']
        paths['vertical'] = _path(
            topo, model, readings['station'], route['path_nm'], route['limit2']
        )
    if state != _state(topo, raw) or records != topo.to_records():
        raise ArithmeticError(
            'Reading a route changed the captured graphs or public records'
        )
    return dict(
        probe_nm=str(radius),
        families=families,
        readings=readings,
        paths=paths,
        graph={k: state[k] for k in ('result_key', 'wet_key', 'dry_key')},
        dry_cells=len(state['dry_cells']),
    )


def evaluate(library: Path) -> dict:
    """Compare the same SciPy/Qhull inputs in serial, with one worker per cut."""
    if not __debug__:
        raise RuntimeError(
            'The public inventory comparison requires enabled assertions'
        )
    cases = reference_cases()
    ext = _load_extension(library)
    results: dict[str, list[dict]] = {}
    for name, source in ref.models().items():
        expected = cases[name]
        network = build_network(source)
        results[name] = []
        for radius in map(F, expected['radii_nm']):
            with patch.object(
                region_graph, '_load_installed_extension', return_value=None
            ):
                py = read_cut(source, network, expected, radius, 'python')
            with patch.object(
                region_graph, '_load_installed_extension', return_value=ext
            ):
                native = read_cut(source, network, expected, radius, 'rust')
            if native != py:
                raise ArithmeticError(f'Backends disagree on {name} at {radius} nm')
            results[name].append(py)
            print(name, float(radius), py['families'], flush=True)
    return dict(
        schema='topomt.benchlab.fold-roof-replay/1',
        reference_sha256=REFERENCE,
        matched_backends=['python', 'rust'],
        cases=results,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, evaluate(args.rust_library))
