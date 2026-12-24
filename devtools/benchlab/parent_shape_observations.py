"""Exercise local shape evidence on captured Topography parents in BenchLab."""

import argparse
import json
from copy import deepcopy
from dataclasses import asdict, replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import topomt as tpm
from devtools.benchlab import partly_covered_groove as roof
from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.bent_course_recovery import _receive
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.catalog_topology import PDBS, read_reference
from devtools.benchlab.folded_course_transfer import ROOT, _binding, _read, _route
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_wet_shape import _measure_spans, _supported_runs
from devtools.benchlab.open_depression_depth import _event
from devtools.benchlab.well_collar import _bounds, build_network
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import Model
from topomt import pyunitwizard as puw
from topomt.topography.spatial_support import SpatialSupport

SHAPE = ROOT / 'local_shape_v1.json.gz'
COURSES = ROOT / 'support_selection_v1.json.gz'
TRANSFERS = ROOT / 'folded_course_transfer_v1.json.gz'
ROOF_COURSE = roof.CASE / 'interior_course_v1.json.gz'
RECORD_SCHEMA = 'topomt.benchlab.parent-shape-evidence/1'


def _reference(topo: tpm.Topography, feature_id: str, kind: str) -> SpatialSupport:
    support = topo.get_feature_spatial_support(feature_id)
    if not isinstance(support, SpatialSupport) or support.kind != kind:
        description = kind.replace('probe_center_', 'probe-center ')
        raise ValueError(f'Expected a captured {description} for {feature_id}')
    return support


def read_parent_observations(
    topo: tpm.Topography, parent_id: str, evidence: dict
) -> dict:
    """Read trusted BenchLab evidence against its original Topography capture."""
    spatial = _reference(topo, parent_id, 'probe_center_region')
    parent_support = asdict(spatial)
    if (
        evidence.get('schema') != RECORD_SCHEMA
        or parent_support != evidence['parent_support']
    ):
        raise ValueError('Shape evidence belongs to a different captured region')
    profile = topo.get_feature_depth_profile(parent_id)
    opening = evidence['opening']
    public_opening = profile['openings'].get(opening)
    if public_opening is None or (mouth := public_opening['mouth_id']) is None:
        raise ValueError('The measured opening no longer has its original mouth')
    mouth_support = asdict(_reference(topo, mouth, 'probe_center_opening'))
    if mouth_support != evidence['mouth_support']:
        raise ValueError('Shape evidence belongs to a different captured opening')
    context = topo.input_context
    if context is None or context.source_id != spatial.context.source_id:
        raise ValueError('The captured result has lost its original input context')
    selected_atoms = set(map(int, context.atom_indices))
    if (
        profile['result_key'] != spatial.context.result_key
        or not set(public_opening['atom_indices']) <= selected_atoms
    ):
        raise ValueError(
            'The opening measurement lost its captured context or source atoms'
        )
    routes = {}
    for key, route in evidence['routes'].items():
        path = puw.quantity(_route(route['path_nm']), 'nm')
        result = topo.get_feature_route_clearance(parent_id, path)
        exits = [[], [opening]] if route['role'] == 'to_mouth' else [[], []]
        if (
            result['status'] != 'measured'
            or result['endpoint_opening_ids'] != exits
            or result['result_key'] != spatial.context.result_key
            or result['mesh_key'] != spatial.context.geometry_key
        ):
            raise ValueError(
                'The saved route is unverified on its captured parent or mouth'
            )
        witnesses = result['limiting_positions']
        limiters = sorted(
            {atom for witness in witnesses for atom in witness['atom_indices']}
        )
        if not limiters or not set(limiters) <= selected_atoms:
            raise ValueError('The route lost its source atom mapping')
        routes[key] = dict(
            role=route['role'],
            route_nm=result['route_nm'],
            endpoint_opening_ids=exits,
            capacity_nm=list(map(str, _bounds(result['capacity_interval'], 'nm'))),
            clearance_atom_indices=limiters,
            limiting_positions=witnesses,
        )
    return dict(
        parent_id=parent_id,
        parent_type=profile['feature_type'],
        access_status=profile['status'],
        parent_support=parent_support,
        mouth_id=mouth,
        mouth_support=mouth_support,
        opening=opening,
        opening_atom_indices=public_opening['atom_indices'],
        routes=routes,
        summary=evidence['summary'],
        observations=deepcopy(evidence['observations']),
        access=deepcopy(evidence['access']),
        policy=deepcopy(evidence['policy']),
    )


def _bounds_for(spans: list[dict], key: str) -> list[str] | None:
    if any(s.get(key) is None for s in spans):
        return None
    bounds = [tuple(map(F, s[key])) for s in spans]
    return [str(min(v[0] for v in bounds)), str(max(v[1] for v in bounds))]


def _span_reason(span: dict) -> str:
    if 'depth_nm' not in span:
        return 'first_wall_unresolved'
    if 'width_nm' not in span:
        return 'transverse_width_unresolved'
    if span['shape'] == 'unresolved':
        return 'depth_width_bounds_overlap'
    return 'run_extent_unqualified'


def _span_groups(
    spans: list[dict], runs: list[dict]
) -> list[tuple[int, int, str | None]]:
    starts = {tuple(row['start_nm']): i for i, row in enumerate(spans)}
    stops = {tuple(row['stop_nm']): i + 1 for i, row in enumerate(spans)}
    groups: list[tuple[int, int, str | None]] = []
    cursor = 0
    for run in runs:
        lo, hi = starts[tuple(run['start_nm'])], stops[tuple(run['stop_nm'])]
        if not cursor <= lo < hi:
            raise ArithmeticError('Accepted runs do not partition the observed support')
        if cursor < lo:
            groups.append((cursor, lo, None))
        groups.append((lo, hi, run['shape']))
        cursor = hi
    if cursor < len(spans):
        groups.append((cursor, len(spans), None))
    return groups


def _route_record(path: list, role: str = 'interior') -> dict:
    return dict(path_nm=path, role=role)


def _bundle(topo: tpm.Topography, ids: dict, opening: int, body: dict) -> dict:
    return dict(
        schema=RECORD_SCHEMA,
        opening=opening,
        parent_support=asdict(_reference(topo, ids['parent'], 'probe_center_region')),
        mouth_support=asdict(_reference(topo, ids['mouth'], 'probe_center_opening')),
        **body,
    )


def _planar(model: Model, route: dict, measured: dict) -> dict:
    stored = route['layers'][0]
    path = _route(stored['path_nm'])
    if (
        measured['result_key'] != route['result_key']
        or measured['parent'] != route['parent']
    ):
        raise ArithmeticError('The shape study and course identify different captures')
    z = path[0][2]
    if any(p[2] != z for p in path):
        raise ArithmeticError('The planar measurement needs its original inset plane')
    spans = _measure_spans(model, path, model.probe)
    runs = _supported_runs(spans)
    if spans != measured['spans'] or runs != measured['accepted_runs']:
        raise ArithmeticError('The original geometric bounds did not reproduce')
    labels = {run['shape'] for run in runs}
    summary = 'mixed' if len(labels) > 1 else next(iter(labels), 'unresolved')
    observations = []
    routes = {}
    for i, (lo, hi, shape) in enumerate(_span_groups(spans, runs)):
        sections = spans[lo:hi]
        points = [sections[0]['start_nm'], *(s['stop_nm'] for s in sections)]
        name = f'span-{i + 1}'
        routes[name] = _route_record([[p[0], p[1], str(z)] for p in points])
        observations.append(
            dict(
                state='admitted' if shape else 'unresolved',
                shape=shape,
                location=dict(kind='course_span', route=name, span_indices=[lo, hi]),
                depth_nm=_bounds_for(sections, 'depth_nm'),
                width_nm=_bounds_for(sections, 'width_nm'),
                continuous_length_nm=[
                    str(sum((F(row['length_nm'][side]) for row in sections), F(0)))
                    for side in (0, 1)
                ],
                sections=sections,
                reasons=sorted({_span_reason(s) for s in sections})
                if shape is None
                else [],
            )
        )
    return dict(
        summary=summary,
        routes=routes,
        observations=observations,
        access=None,
        policy=dict(
            source=SHAPE.name,
            section_depth_in_probe_radii=stored['depth_in_probe_radii'],
            depth_reference='mouth_plane_first_wall',
            width_reference='transverse_half_depth',
        ),
    )


def _corner(model: Model, prior: dict, transfer: dict) -> dict:
    if (
        model.digest != prior['model_sha256']
        or prior['result_key'] != transfer['result_key']
    ):
        raise ArithmeticError(
            'The transfer and corner frame identify different captures'
        )
    (layer,) = [s for s in transfer['transfers'] if s['fraction'] == '1/32']
    (section,) = layer['sections']
    if section['width_at_inset_nm'] is not None:
        raise ArithmeticError('The reserved corner must retain its unresolved width')
    return dict(
        summary='unresolved',
        routes=dict(
            retained_course=_route_record(layer['longest_public_route']['path_nm'])
        ),
        observations=[
            dict(
                state='unresolved',
                shape=None,
                location=dict(kind='course_span', route='retained_course'),
                depth_nm=section['entry_depth_nm'],
                width_nm=None,
                continuous_length_nm=layer['longest_clear_nm'],
                reasons=['transverse_width_unresolved'],
                sections=layer['sections'],
            )
        ],
        access=None,
        policy=dict(
            source=TRANSFERS.name,
            inset_fraction=layer['fraction'],
            original_course_length_nm=layer['course_length_nm'],
            depth_reference='carrier_plane_first_wall',
            width_reference='transverse_at_inset',
        ),
    )


def _covered(model: Model, transfer: dict) -> dict:
    (layer,) = [s for s in transfer['transfers'] if s['scale'] == '1/32']
    exit_record = layer['exit']
    (station,) = _route([exit_record['station_nm']])
    if (
        exit_record['direct_up']
        or _event(model, station, (F(0), F(0), F(1)))['kind'] != 'wall'
        or exit_record['detour_nm'][0] != exit_record['station_nm']
        or exit_record['endpoint_opening'] != transfer['opening']
    ):
        raise ArithmeticError(
            'The transferred station lost its checked access evidence'
        )
    return dict(
        summary='unresolved',
        routes=dict(detour=_route_record(exit_record['detour_nm'], 'to_mouth')),
        observations=[
            dict(
                state='unresolved',
                shape=None,
                location=dict(kind='station', point_nm=exit_record['station_nm']),
                depth_nm=exit_record['inward_floor_nm'],
                width_nm=exit_record['transverse_width_nm'],
                continuous_length_nm=None,
                reasons=['point_measurement_only'],
            )
        ],
        access=dict(
            position_nm=exit_record['station_nm'],
            direct_up=False,
            overhead_wall_nm=exit_record['upward_wall_nm'],
            route='detour',
        ),
        policy=dict(
            source=TRANSFERS.name,
            shift_nm=layer['shift_nm'],
            depth_reference='station_to_floor',
            width_reference='transverse_at_station',
        ),
    )


def _roundtrip(case: str, topo: tpm.Topography, parent: str, evidence: dict) -> dict:
    expected = read_parent_observations(topo, parent, evidence)
    restored, restored_id, stored = _restore((topo, parent, json.dumps(evidence)))
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        again = read_parent_observations(restored, restored_id, json.loads(stored))
        if again != expected or restored.to_records() != topo.to_records():
            raise ArithmeticError(
                'The snapshot changed the registered bound observation'
            )
        restored.rename_feature(parent, 'benchlab-parent')
        restored.rename_feature(expected['mouth_id'], 'benchlab-mouth')
        renamed = read_parent_observations(
            restored, 'benchlab-parent', json.loads(stored)
        )
    if renamed != {
        **expected,
        'parent_id': 'benchlab-parent',
        'mouth_id': 'benchlab-mouth',
    }:
        raise ArithmeticError('Renaming changed the recorded shape support or route')
    # The reproducible report describes a successful live binding and is
    # not a loader for another captured occurrence with a fresh source ID.
    for key in ('parent_support', 'mouth_support'):
        del expected[key]['context']['source_id']
    return dict(case=case, roundtrip_preserved=True, rename_preserved=True, **expected)


def _alias_guards(topo: tpm.Topography, model: Model, saved: dict, parent: str) -> dict:
    separate, _, _, _, _ = _receive(build_network(model), model)
    network = getattr(topo, 'dfnd').network
    later, _, _, _, _ = _receive(network, replace(model, probe=F(0.15)))
    fresh = _reference(separate, parent, 'probe_center_region')
    reprobed = _reference(later, parent, 'probe_center_region')
    original = saved['parent_support']
    if (
        fresh.context.result_key != original['context']['result_key']
        or fresh.context.source_id == original['context']['source_id']
        or reprobed.context.result_key == fresh.context.result_key
        or reprobed.context.source_id != original['context']['source_id']
    ):
        raise ArithmeticError(
            'The alias controls must distinguish occurrence and query keys'
        )
    try:
        read_parent_observations(separate, parent, saved)
    except ValueError as exc:
        if 'different captured region' not in str(exc):
            raise
    else:
        raise ArithmeticError(
            'An independently captured source accepted saved shape evidence'
        )
    try:
        read_parent_observations(later, parent, saved)
    except ValueError as exc:
        if 'different captured region' not in str(exc):
            raise
    else:
        raise ArithmeticError('A different probe query accepted saved shape evidence')
    return dict(different_capture_same_result=True, same_capture_different_probe=True)


def study() -> dict:
    """Bind frozen shape evidence to four captured parents and reload it."""
    shapes = {row['case']: row for row in _read(SHAPE)['shape']}
    stored = _read(COURSES)
    courses = {row['system']: row for row in stored['planar']}
    transfer = _read(TRANSFERS)
    results = []
    guards = {}
    for name in ('stepped_floor', 'transition'):
        model, _, _ = controls.fixture(name)
        topo, binding, opening = _binding(model, courses[name])
        record = _bundle(
            topo, binding, opening, _planar(model, courses[name], shapes[name])
        )
        results.append(_roundtrip(name, topo, binding['parent'], record))
        if name == 'stepped_floor':
            guards = _alias_guards(topo, model, record, binding['parent'])
    reference = read_reference('edge_cavity')
    (folded,) = [row for row in transfer['corner'] if row['planes'] == 3]
    (prior,) = [row for row in stored['corner'] if row['charted_planes'] == 3]
    (profile,) = [row for row in reference['profiles'] if row['probe_angstroms'] == 1.1]
    model = catalog_hull_model(PDBS['edge_cavity'], reference, profile)
    topo, binding, opening = _binding(model, prior)
    evidence = _bundle(topo, binding, opening, _corner(model, prior, folded))
    results.append(_roundtrip('folded_corner', topo, binding['parent'], evidence))
    (covered,) = [
        row
        for row in transfer['grooves']
        if row['case'] == 'covered' and F(row['probe_nm']) == F(0.14)
    ]
    _, model = roof.fixture()
    model = replace(model, probe=F(0.14))
    # The transfer receipt carries the query. The original course also
    # carries the independent identity of the received atom model.
    (prior,) = [
        row for row in _read(ROOF_COURSE)['covered'] if F(row['probe_nm']) == F(0.14)
    ]
    topo, binding, opening = _binding(model, prior)
    if prior['result_key'] != covered['result_key']:
        raise ArithmeticError(
            'The covered course and transfer identify different queries'
        )
    evidence = _bundle(topo, binding, opening, _covered(model, covered))
    results.append(_roundtrip('covered_groove', topo, binding['parent'], evidence))
    return dict(
        schema='topomt.benchlab.parent-shape-observations/1',
        source_sha256={
            path.name: sha256(path.read_bytes()).hexdigest()
            for path in (SHAPE, COURSES, TRANSFERS, ROOF_COURSE)
        },
        cases=results,
        alias_guards=guards,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
