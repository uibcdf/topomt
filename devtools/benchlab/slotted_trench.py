"""Follow an exposed strip and a persistent interior through the loss of a slot."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from typing import Literal
from unittest.mock import patch

from devtools.benchlab import local_wet_shape as local
from devtools.benchlab import slotted_trench_reference as ref
from devtools.benchlab import terminal_recess as terminal
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.mouth_frame import _rectangular_face
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.shallow_section_routes import _section
from devtools.benchlab.terminal_recess import _pair
from devtools.benchlab.well_collar import _bounds, _overlap
from devtools.benchlab.well_volume_partition import _verified_bounds
from devtools.benchlab.wet_feature_baseline import _incidence
from devtools.benchlab.wet_support_selection import _atlas, _record_route
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd import region_graph

DIGESTS = {
    'shallow': '3c4bebcdd314e16d70bbee1de4287890fc565b14c087acc10f6345fadaa371ac',
    'deep': 'a2b260653c0fab1d56a107d4042d465e5bd7bfe25c718d1c6655054481bde898',
    'boundary': '2ef741180ca8ff65911bb569ffbdea87a8f3b7c72776262f2f9a3a105d967e1a',
    'slot': '280356a47397cdff308ffd0e0800cd5809419dc68410fde9e248a68063da3955',
}


def read(case: str) -> list[dict]:
    """Check the paired study against the original geometry and radius order."""
    row = _read(ref.CASE / f'{case}_v1.json.gz', DIGESTS[case])
    if (
        row['case'] != case
        or row['schema'] != 'topomt.benchlab.slotted-trench/1'
        or row['reference_sha256'] != ref.DIGESTS[case]
        or row['backends'] != ['python', 'rust']
        or tuple(F(r['probe_nm']) for r in row['rows']) != ref.PROBES
    ):
        raise ValueError('Unexpected slotted trench replay')
    return row['rows']


def _measure(model, path):
    spans = local._measure_spans(model, path, model.probe)
    runs = local._supported_runs(spans)
    labels = {r['shape'] for r in runs}
    extent = sum((F(s['length_nm'][0]) for s in spans), F(0))
    admitted = sum((F(s['length_lower_nm']) for s in runs), F(0))
    summary = 'unresolved'
    if len(labels) > 1:
        summary = 'mixed'
    elif len(runs) == 1 and admitted == extent:
        summary = runs[0]['shape']
    return dict(
        status='measured',
        summary=summary,
        spans=spans,
        runs=runs,
        course_lower_nm=str(extent),
        supported_lower_nm=str(admitted),
    )


def _automatic(model, graph, topo, fid):
    openings = graph['openings']
    if not openings:
        return dict(status='enclosed')
    if len(openings) > 1:
        return dict(status='multiple_openings')
    frame = _rectangular_face(model, graph, openings[0]['patch_ids'])
    if frame is None or frame[2] != (0, 0, -1):
        return dict(status='unsupported_carrier')
    path, pieces, vertices = _section(
        _atlas(model), frame[0], frame[2], model.probe / 2
    )
    if not path:
        return dict(status='no_course', pieces=pieces, vertices=vertices)
    route = _record_route(topo, fid, path)
    # The original measurement projects the recovered path back to
    # the roof. Missing first contacts remain unresolved intervals.
    return dict(**_measure(model, path), route=route, pieces=pieces, vertices=vertices)


def _provided(model):
    top = model.domain.upper[2]
    path = [point((i * 7 * ref.H / 4, 0, top)) for i in (-1, 1)]
    if not segment_is_free(model, *path):
        return dict(status='blocked_vertical')
    return _measure(model, path)


def check_paths(row: dict, reference: dict) -> None:
    """Check every endpoint against its own reference patch, including the six-way split."""
    if row['routes'].keys() != reference['routes'].keys():
        raise ArithmeticError('Route set changed')
    for name, path in row['routes'].items():
        expected = reference['routes'][name]
        loc = reference['full']['locations'][name]
        if expected['clear']:
            target = row['openings'].get(str(path['opening']))
            if not target or target['reference'] != loc['opening']:
                raise ArithmeticError('Wrong opening mapped to route')
            if path['status'] != 'measured' or not _overlap(
                _pair(path['capacity_nm']), expected['capacity_nm']
            ):
                raise ArithmeticError('Wrong route capacity')
        elif (path['status'], path['reason'], path['opening']) != (
            'unavailable',
            'blocked_route',
            None,
        ):
            raise ArithmeticError('A blocked route acquired an exit')


def _paths(model, topo, fid, key):
    records = {}
    for name, path in ref.routes(model).items():
        report = topo.get_feature_route_clearance(
            fid, puw.quantity([list(p) for p in path], 'nm')
        )
        if report['result_key'] != key or report['route_nm'] != [
            list(map(str, p)) for p in path
        ]:
            raise ArithmeticError('Unexpected route input')
        row = dict(status=report['status'], reason=report['reason'], opening=None)
        if report['status'] == 'measured':
            start, stop = report['endpoint_opening_ids']
            if start or len(stop) != 1:
                raise ArithmeticError('Unexpected endpoint ownership')
            row.update(
                opening=stop[0],
                capacity_nm=list(map(str, _bounds(report['capacity_interval'], 'nm'))),
            )
        records[name] = row
    return records


def _capture(model, reference, checked, backend):
    topo, raw = terminal._capture(model, backend)
    graph = topo.dfnd.dfn.region_graph
    assignment: dict = {}
    witnesses = _incidence(graph, checked, assignment=assignment)
    _check_public(topo, graph)
    state = _state(topo, raw)
    before = topo.to_records()
    key = state['result_key']
    station = ref.positions(model)['station']
    profile = topo.get_probe_access_profile(
        puw.quantity(list(station), 'nm'), backend=backend
    )
    (sample,) = profile['samples']
    fid = sample['feature_id']
    (component,) = graph['components']
    if (
        not sample['from_capture']
        or sample['result_key'] != key
        or sample['fit'] != 'free'
        or not fid
        or sample['component_id'] != component['id']
        or sample['access'] != ('open' if graph['openings'] else 'enclosed')
        or set(sample['openings'] or {}) != set(component['opening_ids'])
        or tuple(map(F, profile['position_nm'])) != station
    ):
        raise ArithmeticError('Unmatched station')
    region = reference['full']['locations']['station']['region']
    if {assignment['regions'][str(i)] for i in component['region_ids']} != {region}:
        raise ArithmeticError('Unexpected reference component')
    openings = {}
    for o in graph['openings']:
        (rid,) = {assignment['patches'][str(i)] for i in o['patch_ids']}
        openings[str(o['id'])] = dict(
            reference=rid, mouth=sample['openings'][o['id']]['mouth_id']
        )
    measure = topo.get_feature_center_volume(fid)
    bounds = _verified_bounds(measure)
    if measure['result_key'] != key or not _overlap(
        bounds, reference['full']['volume_nm3']
    ):
        raise ArithmeticError('Volume missed reference')
    row = dict(
        probe_nm=str(model.probe),
        state=state,
        witnesses=witnesses,
        station=dict(feature_id=fid, access=sample['access'], fit=sample['fit']),
        openings=openings,
        families={f.feature_id: f.feature_type for f in topo.values()},
        volume_nm3=list(map(str, bounds)),
        routes=_paths(model, topo, fid, key),
        automatic=_automatic(model, graph, topo, fid),
        provided=_provided(model),
    )
    check_paths(row, reference)
    if before != topo.to_records() or state != _state(topo, raw):
        raise ArithmeticError('An observation changed the capture')
    return row


def observe(
    case: str,
    reference: dict,
    backend: Literal['python', 'rust'],
    library: Path | None = None,
) -> dict:
    """Compare all native witnesses and matched exits on one reference input."""
    if not __debug__ or (backend == 'rust') != (library is not None):
        raise ValueError('Use assertions and supply a library only for Rust')
    model = ref.fixture(case, F(reference['probe_nm']))
    checked = CheckedTopology(model, reference['proof'])
    if (
        checked.result['certificate_sha256'] != reference['full']['topology_sha256']
        or model.digest != reference['full']['model_sha256']
    ):
        raise ValueError('Foreign topology proof')
    extension = _load_extension(library) if library is not None else None
    with patch.object(
        region_graph, '_load_installed_extension', return_value=extension
    ):
        return _capture(model, reference, checked, backend)


def study(case: str, library: Path) -> dict:
    """Require the same support and measurements on both strict captures."""
    rows = []
    for source in ref.read(case):
        py = observe(case, source, 'python')
        native = observe(case, source, 'rust', library)
        if py != native:
            raise ArithmeticError('Strict backends disagree')
        rows.append(py)
    return dict(
        schema='topomt.benchlab.slotted-trench/1',
        case=case,
        reference_sha256=ref.DIGESTS[case],
        backends=['python', 'rust'],
        rust_sha256=sha256(library.read_bytes()).hexdigest(),
        rows=rows,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=tuple(ref.LEVELS))
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new destination')
    _write(args.output, study(args.case, args.rust_library))
