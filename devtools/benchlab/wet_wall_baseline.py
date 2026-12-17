"""Follow physical openings and local escape on the six molecular wall controls."""

import argparse
import gzip
import json
from hashlib import sha256
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile

import molsysmt as msm

from devtools.benchlab.catalog_topology import PDBS, STUDIES
from devtools.benchlab.local_exit_reference import (
    ARTIFACTS,
    CASES,
    GROOVE,
    PROTOCOL,
    PROTOCOL_SHA,
    TUBE,
    _checked_bytes,
    _prism,
    _wall_cover,
    model_for,
    receipt,
    station_positions,
    tube_path,
    vertical_exit,
)
from devtools.benchlab.local_exit_study import _observe_received
from devtools.benchlab.public_projection_audit import WALL_OBSERVATIONS, WALL_REFERENCE
from devtools.benchlab.tube_shared_faces import CAPSULE, _fixture
from devtools.benchlab.wet_feature_baseline import (
    _molecular_model,
    _read_molecular,
    _report,
)
from devtools.benchlab.wet_passage import check_passage
from devtools.reference_validator.model import Model, decode_point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from topomt import pyunitwizard as puw


def archive(case: str) -> Path:
    """Locate the versioned observations for one fixed system."""
    return STUDIES / 'artifacts' / f'wet_{case}_v1.json.gz'


def _profile(rows, radius):
    (profile,) = [r for r in rows if r['probe_A'] == radius]
    return profile


def check_identity(case: str, radius: float, model: Model) -> dict:
    """Guard the received and surveyed models independently before any query."""
    saved = json.loads(
        _checked_bytes(ARTIFACTS / 'observations.json', WALL_OBSERVATIONS)
    )
    row = _profile(saved['cases'][case], radius)
    if (
        saved['protocol_sha256'] != PROTOCOL_SHA
        or saved['reference_sha256'] != WALL_REFERENCE
        or row['model_sha256'] != model_for(case, radius).digest
        or row['public_model_sha256'] != model.digest
    ):
        raise ValueError('Changed molecular model, survey or wall protocol')
    return row


def receive(case: str, radius: float) -> tuple[object, list[int] | str, Model]:
    """Bind full-precision tube positions or a catalog PDB to the molecular reader."""
    if case == TUBE:
        system, fixture, digest = _fixture({'tube': case})
        selection = fixture['source_atom_indices']
        source = system
    else:
        source = str(PDBS[case])
        system = msm.convert(source, to_form='molsysmt.MolSys')
        selection = 'all'
        digest = receipt(case)['pdb_sha256']
    model = _molecular_model(system, radius, digest, selection)
    check_identity(case, radius, model)
    return source, selection, model


def _catalog(case, radius):
    (row,) = [r for r in receipt(case)['profiles'] if r['probe_angstroms'] == radius]
    return row


def _verify(case, radius, model, directory):
    key = str(radius).replace('.', '_')
    if case == TUBE:
        # The capsule contains separate proofs before and after molecular receiving.
        summary = json.loads((CAPSULE / 'summary.json').read_bytes())
        path = CAPSULE / 'receiving.zip'
        _checked_bytes(path, summary['archive_sha256'])
        name = f'outputs/narrow_{key}/reference/certificate.json'
        with ZipFile(path) as capsule:
            data = capsule.read(name)
        if sha256(data).hexdigest() != summary['members'][name]:
            raise ValueError('Changed molecular tube certificate')
        proof = json.loads(data)['topology_certificate']
    elif directory is None:
        proof = topology_certificate(model)
    else:
        proof = json.loads((directory / case / key / 'certificate.json').read_bytes())
    checked = CheckedTopology(model, proof)
    if case != TUBE and directory is not None:
        if (
            checked.result['certificate_sha256']
            != _catalog(case, radius)['certificate_sha256']
        ):
            raise ValueError('Changed archived wall certificate')
    return checked


def _boundary_ids(checked, points):
    # A checked query admits at most 32 anchors. Both lattices have 49 openings.
    keys = []
    for start in range(0, len(points), 32):
        anchors = {str(i): p for i, p in enumerate(points[start : start + 32])}
        found = checked.query_anchors(anchors=anchors, pairs=[])['locations']
        for name in anchors:
            loc = found[name]
            if loc['point_state'] != 'free' or loc['boundary_patch_id'] is None:
                raise ValueError('Expected a free point on the hull')
            keys.append(loc['boundary_patch_id'])
    return keys


def _local_reference(case, radius, checked):
    model = checked.model
    saved = json.loads(_checked_bytes(ARTIFACTS / 'reference.json', WALL_REFERENCE))
    old = _profile(saved['cases'][case], radius)
    if (
        old['model_sha256'] != model_for(case, radius).digest
        or saved['protocol_sha256'] != PROTOCOL_SHA
    ):
        raise ValueError('Changed transect reference')
    n = {TUBE: 2, GROOVE: 1}.get(case, 49)
    (component,) = checked.result['regions']
    path = tube_path(model) if case == TUBE else []
    positions = station_positions(case, path)
    details = {}
    if case == TUBE:
        witnesses = [path[0], path[-1]]
        # Recheck every terminal segment and covered side on the larger atomic radii.
        details['wall_cover'] = _wall_cover(model)
        details['through_path_nm'] = [list(map(str, p)) for p in path]
        if not details['wall_cover']['facets']:
            raise ValueError('Missing lateral cover')
        exits = [None] * len(positions)
    else:
        if case == GROOVE and _prism() != saved['groove_prism']:
            raise ValueError('Changed groove prism proof')
        witnesses = [
            decode_point(p) for p in _catalog(case, radius)['opening_points_nm']
        ]
        ends = [vertical_exit(model, p) for p in positions]
        if any(p is None for p in ends):
            raise ValueError('Missing vertical escape')
        endpoints = [list(map(str, p)) for p in ends]
        if endpoints != old['upward_endpoints_nm']:
            raise ValueError('Changed upward endpoints')
        exits = _boundary_ids(checked, ends)
        if len(set(exits)) != 1:
            raise ValueError('Expected all upward paths to use one opening')
        details['upward_endpoints_nm'] = endpoints
    boundaries = _boundary_ids(checked, witnesses)
    if (
        len(boundaries) != n
        or len(set(boundaries)) != n
        or set(boundaries) != set(component['boundary_patch_ids'])
        or [key is not None for key in exits] != old['local_exits']
    ):
        raise ValueError('Changed reference boundaries or local escape')
    return dict(
        region_id=component['region_id'],
        centers_nm=[list(map(str, p)) for p in positions],
        exit_boundaries=exits,
        boundary_ids=boundaries,
        witnesses_nm=[list(map(str, p)) for p in witnesses],
        **details,
    )


def match(public: list[dict], assignment: dict, local: dict, wall: dict) -> list[dict]:
    """Join public supports to independent openings and station witnesses."""
    (parent,) = [p for p in public if p['type'] != 'mouth']
    regions = set(parent['region_ids'])
    if {assignment['regions'].get(str(i)) for i in regions} != {local['region_id']}:
        raise ValueError('Parent region differs from the reference')
    openings = {o['id']: o for o in parent['openings']}
    by_id = {}
    matches = []
    for observed in wall['openings']:
        oid = observed['id']
        index = observed['reference_witness']
        if (
            oid not in openings
            or oid in by_id
            or not 0 <= index < len(local['boundary_ids'])
        ):
            raise ValueError('Unknown or repeated opening')
        opening = openings[oid]
        key = local['boundary_ids'][index]
        physical = {assignment['patches'].get(str(i)) for i in opening['patch_ids']}
        if (
            observed['witness_nm'] != local['witnesses_nm'][index]
            or opening['patch_ids'] != observed['patch_ids']
            or physical != {key}
        ):
            raise ValueError('Opening witness and public patches disagree')
        by_id[oid] = key
        matches.append(
            dict(
                feature_id=parent['id'],
                opening_id=oid,
                mouth_id=opening['mouth_id'],
                boundary_patch_id=key,
                reference_witness=index,
            )
        )
    if by_id.keys() != openings.keys() or sorted(by_id.values()) != sorted(
        local['boundary_ids']
    ):
        raise ValueError('Missing physical opening')
    for i, (station, center, key) in enumerate(
        zip(
            wall['stations'], local['centers_nm'], local['exit_boundaries'], strict=True
        )
    ):
        oid = station['exit_opening_id']
        if (
            station['center_nm'] != center
            or not station['region_ids']
            or not regions.issuperset(station['region_ids'])
            or sorted(station['globally_reachable_openings']) != sorted(by_id)
        ):
            raise ValueError('Station lost its component or reachable openings')
        if key is None:
            if (
                oid is not None
                or station['local_exit'] != 'ruled_out'
                or station['candidate_hull_patch_ids']
                or station['exit_point_nm'] is not None
            ):
                raise ValueError('Unexpected local exit in a covered band')
        elif (
            by_id.get(oid) != key
            or station['local_exit'] != 'proved'
            or station['exit_point_nm'] != local['upward_endpoints_nm'][i]
        ):
            raise ValueError('Local escape reaches the wrong opening')
    return matches


def _walls(case, radius, backend, model, topo):
    previous = check_identity(case, radius, model)
    result = _observe_received(
        case, radius, backend, model, topo, getattr(topo, 'dfnd'), model
    )
    # Survey and reader share the same stations. Only the tube has different
    # atomic radii. Keep all fresh distance bounds, even when the first hit agrees.
    changes = 0
    for now, old in zip(result['stations'], previous['stations'], strict=True):
        if now['center_nm'] != old['center_nm']:
            raise ValueError('Changed wall station')
        for ray, earlier in zip(now['rays'], old['rays'], strict=True):
            if (ray['kind'], ray['atoms']) != (earlier['kind'], earlier['atoms']):
                raise ValueError('Changed first event or limiting atom on a ray')
            changes += ray['distance_nm'] != earlier['distance_nm']
    if changes and model.digest == previous['model_sha256']:
        raise ValueError('Different distance bounds on the same model')
    return dict(
        survey_model_sha256=previous['model_sha256'],
        survey_atom_radius_nm=previous['survey_atom_radius_nm'],
        changed_distance_bounds=changes,
        stations=result['stations'],
        openings=result['openings'],
    )


def _observe(case, radius, backend, source, selection, checked, local):
    model = checked.model
    topo, public, costs = _read_molecular(source, selection, radius, backend, model)
    data = getattr(topo, 'dfnd')
    assignment: dict[str, dict[str, str]] = {}
    row, costs['witnesses'] = _report(
        case,
        radius,
        checked,
        'input_sha256' if case == TUBE else 'pdb_sha256',
        data,
        public,
        assignment=assignment,
    )
    row['assignment'] = assignment
    row['reference']['local'] = local
    coverage = row['coverage']
    # Public depth profiles expose openings, but no station-level escape measurement.
    coverage.update(
        public_local_escape='unavailable',
        local_escape='pending',
        passage_checks='pending',
    )
    if not row['errors']:
        stage = 'local_escape'
        try:
            start = perf_counter()
            row['wall'] = _walls(case, radius, backend, model, topo)
            row['matches'] = match(public, assignment, local, row['wall'])
            costs['local_escape'] = perf_counter() - start
            coverage[stage] = 'pass'
            stage = 'passage_checks'
            if any(p['type'] == 'channel' for p in public):
                start = perf_counter()
                row[stage] = check_passage(
                    public, data.dfn.region_graph, model, len(local['boundary_ids'])
                )
                costs['passage'] = perf_counter() - start
                coverage[stage] = 'pass'
            else:
                coverage[stage] = 'not applicable'
        except (AssertionError, ValueError) as error:
            row['errors'].append(str(error) or f'Failed {stage} assertion')
            coverage[stage] = 'discrepancy'
    return row, costs


def audit(case: str, backends: list[str], directory: Path | None = None) -> dict:
    """Check each model once, then replay the molecular query for each backend."""
    if not backends or len(backends) != len(set(backends)):
        raise ValueError('Specify each backend once')
    profiles = []
    for radius in PROTOCOL[case]['probes_A']:
        start = perf_counter()
        source, selection, model = receive(case, radius)
        checked = _verify(case, radius, model, directory)
        local = _local_reference(case, radius, checked)
        reference = perf_counter() - start
        runs = {}
        for backend in backends:
            row, costs = _observe(
                case, radius, backend, source, selection, checked, local
            )
            print(
                json.dumps(
                    dict(
                        backend=backend,
                        radius_A=radius,
                        unit='s',
                        reference=reference,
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
    return dict(
        schema='topomt.benchlab.wet-walls/1',
        case=case,
        protocol_sha256=PROTOCOL_SHA,
        survey_sha256=WALL_OBSERVATIONS,
        profiles=profiles,
        query=dict(
            method='dfnd',
            selection=selection,
            frame=0,
            radii_model='vdw',
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
            min_size=0,
            workers=1,
        ),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument(
        '--backend', action='append', choices=('python', 'rust'), required=True
    )
    parser.add_argument('--certificates', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        record = audit(args.case, args.backend, args.certificates)
    with args.output.open('xb') as stream:
        payload = json.dumps(record, sort_keys=True, allow_nan=False).encode()
        stream.write(gzip.compress(payload, mtime=0))
    if record['profiles'][-1]['errors']:
        raise SystemExit(f'Wall baseline stopped. See {args.output}.')
