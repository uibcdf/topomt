"""Follow the center and four ends of each chamber through the DFND adapter."""

import argparse
import gzip
import json
from pathlib import Path
from time import perf_counter
from typing import Literal

from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.component_scoped_evaluation import REFERENCE
from devtools.benchlab.four_window_chamber_reference import CASE, _measure_with_context
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.offset_window import STATES, config, model
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.wet_feature_baseline import _report
from devtools.benchlab.wet_passage import check_passage
from devtools.benchlab.wet_readback import read_registry
from devtools.reference_validator.model import Model, decode_point
from devtools.reference_validator.verify.context import CheckedTopology
from topomt import pyunitwizard as puw
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.data import DFNDData
from topomt.topography.Topography import Topography


def archive(state: str) -> Path:
    """Return the study artifact for one geometry with three probe sizes."""
    return CASE / f'wet_{state}_windows_v1.json.gz'


def cuts(state: str) -> list[dict]:
    """Check the preregistered three-probe schedule and archived references."""
    source = _read('offset_window_reference_v1.json.gz', REFERENCE)
    rows = source['states'][state]['cuts']
    if [c['probe_nm'] for c in rows] != config()['probe_radii_nm']:
        raise ValueError('Changed window probe schedule')
    return rows


def query(source: Model, backend: Literal['python', 'rust']) -> tuple[Topography, dict]:
    """Run the array entry point and public adapter on the supplied radii."""
    start = perf_counter()
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity([[float(x) for x in a.center] for a in source.atoms], 'nm'),
        puw.quantity([float(a.radius) for a in source.atoms], 'nm'),
        atom_indices=[a.source_id for a in source.atoms],
    )
    prepared = perf_counter()
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=float(source.probe),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        backend=backend,
        min_size=0,
        workers=1,
    )
    decomposed = perf_counter()
    topo = _topography_from_dfnd_result(None, network, raw)
    end = perf_counter()
    return topo, dict(
        query=end - start,
        substrate=prepared - start,
        decomposition=decomposed - prepared,
        adapter=end - decomposed,
    )


def check_input(data: DFNDData, source: Model) -> None:
    """Require the exact source, the center hull and the specified policies."""
    _check_model(data, source)
    params = data.dfn.parameters
    if (
        params['selection'] != 'array'
        or params['radii_model'] != 'provided'
        or params['mesh_config']['structure_indices'] != 0
        or params['dry_adjacency'] != 'positive_area'
        or params['connectivity_policy'] != 'shared_faces'
        or params['min_size'] != 0
    ):
        raise ValueError('Window adapter policy changed')


def _owner(ids, assignment):
    keys = {assignment.get(str(i)) for i in ids}
    if len(keys) != 1 or None in keys:
        raise ValueError('Mixed or absent witness ownership')
    return keys.pop()


def match(public: list[dict], assignment: dict, hull: dict) -> dict:
    """Join the detached public supports to checked components and terminal points."""
    owners = {}
    mouths = {}
    for parent in public:
        if parent['type'] == 'mouth':
            continue
        key = _owner(parent.get('region_ids', []), assignment['regions'])
        if key in owners or key not in hull['incidence']:
            raise ValueError('Repeated or unknown physical component')
        owners[key] = parent['id']
        ends = set()
        for opening in parent['openings']:
            boundary = _owner(opening['patch_ids'], assignment['patches'])
            if boundary in mouths or opening['mouth_id'] not in parent['children']:
                raise ValueError('Repeated opening or missing mouth')
            mouths[boundary] = opening['mouth_id']
            ends.add(boundary)
        if ends != set(hull['incidence'][key]):
            raise ValueError('Physical exits belong to a different component')
    if owners.keys() != hull['incidence'].keys():
        raise ValueError('Missing physical component')
    tips = hull['locations']
    central = tips['center']['region']
    named = {}
    for name, tip in tips.items():
        if name == 'center' or not tip['free']:
            continue
        if tip['region'] != central or tip['opening'] not in mouths:
            raise ValueError('Terminal point is outside the central component')
        named[name] = mouths[tip['opening']]
    if len(set(named.values())) != len(named) or len(named) != len(mouths):
        raise ValueError('Incomplete or ambiguous terminal assignment')
    return dict(owners=owners, center=owners[central], mouths=named)


def _inclusion(previous: CheckedTopology, current: CheckedTopology) -> dict[str, str]:
    # At a larger probe radius a connected free set is contained in one
    # earlier component. One certified representative identifies that owner.
    before, after = previous.model, current.model
    if (
        before.probe >= after.probe
        or before.atoms != after.atoms
        or before.domain != after.domain
    ):
        raise ValueError(
            'Inclusion requires fixed obstacles and increasing probe radii'
        )
    reps = {
        r['region_id']: decode_point(r['representative'])
        for r in current.result['regions']
    }
    locations = previous.query_anchors(anchors=reps, pairs=[])['locations']
    if any(v['point_state'] != 'free' for v in locations.values()):
        raise ValueError(
            'A larger-probe representative is missing at the smaller radius'
        )
    return {k: v['region_id'] for k, v in locations.items()}


def _observe(state, cut, checked, backend):
    topo, times = query(checked.model, backend)
    start = perf_counter()
    public = read_registry(topo)
    times['reading'] = perf_counter() - start
    data = getattr(topo, 'dfnd')
    check_input(data, checked.model)
    assignment: dict[str, dict[str, str]] = {}
    row, times['witnesses'] = _report(
        state,
        10 * cut['probe_nm'],
        checked,
        'input_sha256',
        data,
        public,
        assignment=assignment,
    )
    row['assignment'] = assignment
    start = perf_counter()
    coverage = row['coverage']
    coverage['landmarks'] = 'pending'
    coverage['passage_checks'] = (
        'pending' if cut['hull']['openings'] else 'not applicable'
    )
    if not row['errors']:
        stage = 'landmarks'
        try:
            row['matches'] = match(public, assignment, cut['hull'])
            coverage[stage] = 'pass'
            if cut['hull']['openings']:
                stage = 'passage_checks'
                row['passage_checks'] = check_passage(
                    public, data.dfn.region_graph, checked.model, 4
                )
                coverage[stage] = 'pass'
        except ValueError as error:
            row['errors'].append(str(error))
            coverage[stage] = 'discrepancy'
    times['landmarks_and_passage'] = perf_counter() - start
    return row, times


def audit(state: str, backends: list[str]) -> dict:
    """Verify each reference before querying either backend and stop on disagreement."""
    if not backends or len(set(backends)) != len(backends):
        raise ValueError('Select at least one backend and use each only once')
    profiles = []
    previous = None
    for cut in cuts(state):
        start = perf_counter()
        source = model(state, cut['probe_nm'])
        _, tips, _ = landmarks('long_arm', source)
        physical, checked = _measure_with_context(source, tips)
        if any(cut['hull'][k] != v for k, v in physical.items()):
            raise ValueError('Independent hull differs from the registered reference')
        inclusion: dict[str, str] | None = (
            _inclusion(previous, checked) if previous is not None else None
        )
        reference = perf_counter() - start
        runs = {}
        for backend in backends:
            row, costs = _observe(state, cut, checked, backend)
            print(
                json.dumps(
                    dict(
                        backend=backend,
                        radius_nm=cut['probe_nm'],
                        reference=reference,
                        unit='s',
                        **costs,
                    )
                ),
                flush=True,
            )
            runs[backend] = row
            if row['errors']:
                break
        row = runs[backends[0]]
        if any(other != row for other in runs.values()):
            row = dict(errors=['Backend disagreement'], runs=runs)
        profiles.append(row)
        if row['errors']:
            break
        if inclusion is None:
            row['coverage']['inclusion'] = 'not applicable'
        else:
            old = profiles[-2]['matches']
            new = row['matches']
            row['reference']['inclusion'] = inclusion
            row['from_previous'] = {
                new['owners'][k]: old['owners'][v] for k, v in inclusion.items()
            }
            if row['from_previous'][new['center']] != old['center']:
                row['coverage']['inclusion'] = 'discrepancy'
                row['errors'].append('Central region lost its earlier owner')
                break
            row['coverage']['inclusion'] = 'pass'
        previous = checked
    return dict(
        schema='topomt.benchlab.wet-windows/1',
        state=state,
        profiles=profiles,
        reference_sha256=REFERENCE,
        query=dict(
            entry='adapter',
            selection='array',
            frame=0,
            radii_model='provided',
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
            min_size=0,
            workers=1,
        ),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('state', choices=STATES)
    parser.add_argument(
        '--backend', action='append', choices=('python', 'rust'), required=True
    )
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        record = audit(args.state, args.backend)
    with args.output.open('xb') as stream:
        stream.write(
            gzip.compress(
                json.dumps(record, sort_keys=True, allow_nan=False).encode(), mtime=0
            )
        )
    if record['profiles'][-1]['errors']:
        raise SystemExit(f'Window baseline stopped. See {args.output}.')
