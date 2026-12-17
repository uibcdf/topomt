"""Replay the five molecular controls of the wet delivery plan in 45127ab."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path
from time import perf_counter
from typing import Literal

import molsysmt as msm

import topomt as tpm
from devtools.benchlab.catalog_topology import STUDIES, _received_model
from devtools.benchlab.check_shared_faces import check_witness_partitions
from devtools.benchlab.trajectory_frames import _timed_stages
from devtools.benchlab.wet_readback import read_registry, transfer_errors
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from topomt import pyunitwizard as puw

ARCHIVE = STUDIES / 'artifacts/wet_feature_baseline_v1.json'
PDB_DIGESTS = {
    'regular_tetrahedron': '17eeb38f00de48c0db1d2ae0e28027f96f8b4f12da120e1e3b3a1c54683a841d',
    'separated_gates': '643643ccbb4820cbc4e7f19e4b226bba1bad420ffeef06893d37188fd0fe8132',
}
# One entry per finite component, including a zero for an enclosed component.
PROFILES: tuple[tuple[str, float, list[int]], ...] = (
    ('regular_tetrahedron', 1.2, [4]),
    ('regular_tetrahedron', 1.4, [0]),
    ('regular_tetrahedron', 1.7, []),
    ('separated_gates', 1.0, [1]),
    ('separated_gates', 1.4, [1, 1]),
)


def reference(pdb: Path, probe_angstroms: float) -> CheckedTopology:
    """Verify the power-cell proof on the molecular input before running DFND."""
    digest = sha256(pdb.read_bytes()).hexdigest()
    if digest != PDB_DIGESTS.get(pdb.stem):
        raise ValueError(f'{pdb.stem} PDB digest changed')
    system = msm.convert(str(pdb), to_form='molsysmt.MolSys')
    model = _molecular_model(system, probe_angstroms, digest)
    return CheckedTopology(model, topology_certificate(model))


def _molecular_model(system, probe_angstroms, digest, selection='all') -> Model:
    coords = msm.get(system, coordinates=True, structure_indices=0, selection=selection)
    xyz = puw.get_value(coords, to_unit='nm')[0]
    vdw = msm.physchem.get_atomic_radius(
        system, element='atom', definition='vdw', selection=selection
    )
    radii = puw.get_value(vdw, to_unit='nm')
    ids = range(len(xyz)) if selection == 'all' else selection
    atoms = tuple(
        Atom(i, point(c.tolist()), float(r))
        for i, c, r in zip(ids, xyz, radii, strict=True)
    )
    # Reproduce the declared input route before DFND sees the probe. A
    # conversion through pm can differ from direct Å to nm by one binary64 step.
    probe = puw.standardize(puw.quantity(probe_angstroms, 'angstroms'))
    box = Box(point(xyz.min(axis=0).tolist()), point(xyz.max(axis=0).tolist()))
    return Model(
        atoms,
        float(puw.get_value(probe, to_unit='nm')),
        box,
        digest,
        interpretation='received_binary64_nm',
    ).with_center_hull()


def _check_model(data, expected: Model, *, selection='all', min_size=0) -> None:
    received = _received_model(data, expected.source_sha256).with_center_hull()
    params = data.dfn.parameters
    if (
        received != expected
        or params['mesh_config']['structure_indices'] != (0,)
        or params['selection'] != selection
        or params['radii_model'] != 'vdw'
        or params['dry_adjacency'] != 'positive_area'
        or params['connectivity_policy'] != 'shared_faces'
        or params['min_size'] != min_size
        or data.dfn.region_graph['domain'] != 'closed_atomic_center_hull'
    ):
        raise ValueError('Received model or policy differs from the reference input')


def _opening(opening, patches):
    parts = [patches[i] for i in opening['patch_ids']]
    return dict(
        id=opening['id'],
        external_link_key=opening['external_link_key'],
        patch_ids=list(opening['patch_ids']),
        atom_indices=sorted({i for p in parts for i in p['atom_indices']}),
        region_ids=sorted({i for p in parts for i in p['region_ids']}),
    )


def _native(data) -> dict:
    graph = data.dfn.region_graph

    def membership(rows):
        return Counter(
            (r['id'], r['component_key'], tuple(sorted(r['region_ids']))) for r in rows
        )

    if membership(graph['components']) != membership(data.raw['wet_components']):
        raise ValueError('Native wet records differ from the checked region graph')
    components = []
    suppressed = []
    cutoff = data.dfn.parameters['min_size']
    for record in data.raw['wet_components']:
        carriers = {
            graph['nodes'][rid]['tetrahedron_id'] for rid in record['region_ids']
        }
        visible = len(carriers) >= cutoff
        if (
            carriers != set(record['tetrahedron_ids'])
            or visible != record['include_in_compatibility_view']
        ):
            raise ValueError('Reporting filter differs from native carrier support')
        if not visible:
            suppressed.append(record['component_key'])
        owned = [
            _opening(o, graph['patches'])
            for o in graph['openings']
            if o['component_id'] == record['id']
        ]
        components.append(
            dict(
                component_key=record['component_key'],
                family=record['family'],
                atoms=sorted(record['atom_indices']),
                region_ids=sorted(record['region_ids']),
                openings=sorted(owned, key=lambda o: o['id']),
            )
        )
    native = dict(
        result_key=data.dfn.parameters['result_key'],
        components=components,
        dry_cells=sum(
            c['rule'] != 'flat' and not c['region_ids'] for c in graph['cells']
        ),
        dry_banks=len(data.dfn.components.dry),
    )
    if cutoff:
        native['suppressed'] = suppressed
    return native


def _incidence(graph: dict, checked: CheckedTopology, assignment=None) -> dict:
    # The existing checker validates partitions and each patch witness.
    # Additionally verify the reported opening-to-component links themselves.
    result = check_witness_partitions(graph, checked, assignment=assignment)
    for parts, field, expected in (
        (graph['components'], 'region_ids', [r['id'] for r in graph['nodes']]),
        (
            graph['openings'],
            'patch_ids',
            [p['id'] for p in graph['patches'] if p['on_hull']],
        ),
    ):
        if Counter(i for part in parts for i in part[field]) != Counter(expected):
            raise ValueError(f'Incomplete or repeated {field} in native partition')
    links = Counter((o['id'], o['component_id']) for o in graph['openings'])
    inverse = Counter(
        (oid, c['id']) for c in graph['components'] for oid in c['opening_ids']
    )
    owners = {rid: c['id'] for c in graph['components'] for rid in c['region_ids']}
    if links != inverse or any(
        owners[rid] != o['component_id']
        for o in graph['openings']
        for pid in o['patch_ids']
        for rid in graph['patches'][pid]['region_ids']
    ):
        raise ValueError('Inconsistent native opening ownership')
    return result


def _profile(case, radius, expected, backend):
    pdb = tpm.systems[case][case + '.pdb']
    start = perf_counter()
    checked = reference(pdb, radius)
    seconds = perf_counter() - start
    row, costs, _ = _observe(case, radius, expected, backend, str(pdb), checked)
    return row, dict(reference=seconds, **costs)


def _observe(
    case,
    radius,
    expected,
    backend,
    system,
    checked,
    *,
    selection='all',
    min_size=0,
    source_key='pdb_sha256',
):
    """Read the registry before reconciling it with the checked molecular model."""
    proof = checked.result
    counts = sorted(len(c['boundary_patch_ids']) for c in proof['regions'])
    if counts != expected:
        raise ValueError(
            f'Independent topology differs from protocol for {case} at {radius} Å'
        )
    topo, public, costs = _read_molecular(
        system, selection, radius, backend, checked.model, min_size=min_size
    )
    data = getattr(topo, 'dfnd')
    row, costs['witnesses'] = _report(case, radius, checked, source_key, data, public)
    return row, costs, data.dfn.region_graph


def _read_molecular(system, selection, radius, backend, model, *, min_size=0):
    """Capture public observations before inspecting the received DFND input."""
    with _timed_stages() as phases:
        start = perf_counter()
        topo = tpm.get_topography(
            system,
            method='dfnd',
            selection=selection,
            probe_radius=puw.quantity(radius, 'angstroms'),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
            backend=backend,
            workers=1,
            min_size=min_size,
        )
        total = perf_counter() - start
    start = perf_counter()
    public = read_registry(topo)
    reading = perf_counter() - start
    data = getattr(topo, 'dfnd')
    _check_model(
        data,
        model,
        selection=tuple(selection) if isinstance(selection, list) else selection,
        min_size=min_size,
    )
    costs = dict(
        query=total,
        substrate=phases['substrate'],
        decomposition=phases['raw_query'],
        dispatch_and_public=total - phases['substrate'] - phases['raw_query'],
        reading=reading,
    )
    return topo, public, costs


def _report(case, radius, checked, source_key, data, public, *, assignment=None):
    """Compare a detached reading with its native and independent evidence."""
    proof = checked.result
    counts = sorted(len(c['boundary_patch_ids']) for c in proof['regions'])
    native = _native(data)
    start = perf_counter()
    errors = []
    try:
        witnesses = _incidence(data.dfn.region_graph, checked, assignment)
    except ValueError as exc:
        witnesses = None
        errors.append(str(exc))
    match_seconds = perf_counter() - start
    transfer = transfer_errors(public, native)
    row = dict(
        case=case,
        probe=dict(value=radius, unit='angstroms'),
        reference=dict(
            **{source_key: checked.model.source_sha256},
            model_sha256=checked.model.digest,
            certificate_sha256=proof['certificate_sha256'],
            probe=dict(value=float(checked.model.probe), unit='nm'),
            atoms=dict(
                unit='nm',
                source_ids=[a.source_id for a in checked.model.atoms],
                centers=[[float(x) for x in a.center] for a in checked.model.atoms],
                radii=[float(a.radius) for a in checked.model.atoms],
            ),
            opening_counts=counts,
        ),
        public=public,
        native=native,
        witnesses=witnesses,
        errors=errors + transfer,
        coverage=dict(
            incidence='discrepancy' if errors else 'pass',
            transfer='discrepancy' if transfer else 'pass',
            morphology='pending' if counts else 'not applicable',
        ),
    )
    return row, match_seconds


def audit(backend: Literal['python', 'rust']) -> tuple[dict, list[dict]]:
    """Return the panel and wall times in seconds through the first discrepancy."""
    profiles = []
    costs = []
    for case, radius, expected in PROFILES:
        row, timing = _profile(case, radius, expected, backend)
        profiles.append(row)
        costs.append(timing)
        if row['errors']:
            break
    return dict(
        schema='topomt.benchlab.wet-feature-baseline/1',
        protocol='45127ab',
        query=dict(
            method='dfnd',
            selection='all',
            frame=0,
            radii_model='vdw',
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
            min_size=0,
            workers=1,
        ),
        profiles=profiles,
    ), costs


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend', choices=('python', 'rust'), required=True)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        record, timings = audit(args.backend)
    with args.output.open('x') as stream:
        json.dump(record, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')
    print(json.dumps(dict(backend=args.backend, unit='s', profiles=timings)))
    last = record['profiles'][-1]
    if last['errors']:
        raise SystemExit(f'Baseline stopped at {last["case"]}. See {args.output}.')
