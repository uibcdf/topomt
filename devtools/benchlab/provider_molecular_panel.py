"""Replay molecular provider comparisons and check selected locations independently."""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from zipfile import ZipFile

import molsysmt as msm

import topomt as tpm
from devtools.benchlab.catalog_topology import _received_model
from devtools.benchlab.lysozyme_escape import _try_exit, certify_exit
from devtools.benchlab.molecular_probe_sites import atom_axis, compare_probe_sites
from devtools.benchlab.static_molecular_panel import (
    MOLECULAR,
    _capture,
    _opencastp_identity,
    _parents,
    _position,
    _xyz,
    arrays_digest,
    clearance,
    support_overlap,
)
from devtools.reference_validator.model import Model, Tetrahedron
from devtools.reference_validator.verify.geometry import contains
from topomt.dfnd.region_graph import _probe_atlas

SCHEMA = 'topomt.benchlab.molecular-providers/1'
DATA = Path(__file__).resolve().parents[2] / 'topomt/data'
CASES = ('1crn', '1stp', '3ptb', '2pk4', '2lyz')
EXPANDED_CASES = tuple(
    sorted(
        CASES
        + (
            '1brq',
            '1hel',
            '1hfc',
            '1hiv',
            '1ifb',
            '1rop',
            '1snc',
            '1stn',
            '2ifb',
            '3phv',
            '4ca2',
            '4phv',
            '5cna',
            '5dfr',
            '8rat',
        )
    )
)
FPOCKET_REVISION = '4bb0d8447f62fee77e2c3c29f54b5fcaf5e2c066'


def _archive_pdb(archive):
    with ZipFile(archive) as saved:
        (member,) = [name for name in saved.namelist() if name.lower().endswith('.pdb')]
        return saved.read(member)


def carrier_witness(model: Model, atom_ids, position, centers=None) -> dict | None:
    """Check exact containment and positive all-atom probe clearance."""
    if centers is None:
        centers = {atom.source_id: atom.center for atom in model.atoms}
    carrier = Tetrahedron(tuple(centers[i] for i in atom_ids))
    if contains(carrier, position):
        result = clearance(model, [position])
        if result['fit'] == 'free':
            return result
    return None


def verify_inventory(path: Path) -> dict:
    """Verify every original server ZIP and PDB member against OpenCASTp's pins."""
    content = path.read_bytes()
    records = json.loads(content)['molecular_archives']
    for entry in records:
        archive = DATA / Path(entry['source_relative_path']).relative_to('topomt/data')
        if sha256(archive.read_bytes()).hexdigest() != entry['archive_sha256']:
            raise ValueError(f'Archive digest differs for {archive}')
        with ZipFile(archive) as saved:
            matches = [
                name
                for name in saved.namelist()
                if name.lower().endswith('.pdb')
                and sha256(saved.read(name)).hexdigest() == entry['pdb_sha256']
            ]
        if len(matches) != 1:
            raise ValueError(f'Expected one matching PDB member for {archive}')
    profiles = defaultdict(set)
    for entry in records:
        profiles[entry['case']].add(entry['pdb_sha256'])
    return dict(
        inventory_sha256=sha256(content).hexdigest(),
        archives=dict(Counter(row['provider'] for row in records)),
        pdb_ids=len(profiles),
        distinct_pdb_payloads=sum(map(len, profiles.values())),
        ids_with_multiple_payloads=sorted(
            case for case, digests in profiles.items() if len(digests) > 1
        ),
    )


def _shared_carriers(features, geometry, graph, parents):
    by_support = {
        tuple(sorted(cell['atom_indices'])): cell
        for cell in graph['cells']
        if cell['region_ids']
    }
    by_component = {parent['component_id']: parent for parent in parents}
    examples = {}
    rows = []
    for feature in features:
        source_id, mouth_count = feature['source_id'], feature['n_mouths']
        mesh = geometry.mesh
        tetrahedra = mesh.simplex_atom_indices[feature['tetrahedron_indices']]
        supports = [
            tuple(sorted(map(int, geometry.atom_indices_map[tet])))
            for tet in tetrahedra
        ]
        matches = defaultdict(list)
        for atoms in sorted(supports):
            cell = by_support.get(atoms)
            if cell is None:
                continue
            owners = defaultdict(list)
            for node_id in cell['region_ids']:
                node = graph['nodes'][node_id]
                owners[node['component_id']].append((atoms, node['witness_nm']))
            for component, witnesses in owners.items():
                matches[component].append(witnesses)
        rows.append(
            dict(
                source_id=source_id,
                reported_mouths=mouth_count,
                carrier_count=len(supports),
                matches=[
                    dict(
                        feature_id=by_component[c]['feature_id'],
                        dfnd_openings=len(by_component[c]['opening_ids']),
                        shared_carriers=len(witnesses),
                    )
                    for c, witnesses in sorted(matches.items())
                ],
            )
        )
        for c, witnesses in matches.items():
            fid = by_component[c]['feature_id']
            examples[source_id, fid] = [
                witness for carrier in witnesses for witness in carrier
            ]
    return rows, examples


def _original_mouth_points(topo, model, result, source_id, backend):
    data = topo.dfnd
    net = data.network
    atlas = _probe_atlas(net, model.probe, backend)
    local = {int(atom): index for index, atom in enumerate(net.atom_indices_map)}
    feature = next(row for row in result.features if row['source_id'] == source_id)
    output = []
    for mouth in feature['mouths']:
        faces = sorted(
            tuple(sorted(face))
            for face in result.mouth_atom_triplets(source_id, mouth['id'])
        )
        samples = []
        for face in faces[:3]:
            pieces = atlas.support(tuple(sorted(local[atom] for atom in face))).pieces
            sample = dict(atoms=face, atlas_pieces=len(pieces), points=[])
            for piece in pieces[:2]:
                position = _xyz(atlas.witnesses_nm(piece))
                observation = _position(topo, model, position, backend)
                if observation['hull'] == 'boundary' and observation['fit'] == 'free':
                    observation['outward_ray'] = certify_exit(model, [position], face)
                sample['points'].append(observation)
            samples.append(sample)
        output.append(dict(id=mouth['id'], triangle_count=len(faces), sampled=samples))
    return output


def _hull_opening_checks(topo, model, anchor, opening_ids):
    """Check a local exit ray and try straight paths from the common anchor."""
    graph = topo.dfnd.dfn.region_graph
    checks = []
    for opening_id in opening_ids:
        opening = graph['openings'][opening_id - 1]
        ray = path = None
        for patch_id in opening['patch_ids'][:6]:
            patch = graph['patches'][patch_id]
            endpoint = _xyz(patch['witness_nm'])
            face = patch['atom_indices']
            if ray is None:
                ray = certify_exit(model, [endpoint], face)
            if clearance(model, [anchor, endpoint])['fit'] == 'free':
                path = certify_exit(model, [anchor, endpoint], face)
                break
        checks.append(dict(opening_id=opening_id, outward_ray=ray, direct_exit=path))
    return checks


def _certify_examples(topo, model, result, rows, examples, backend):
    ranked = sorted(
        (
            (row['source_id'], row['reported_mouths'], match)
            for row in rows
            for match in row['matches']
        ),
        key=lambda x: (-x[2]['shared_carriers'], x[0], x[2]['feature_id']),
    )
    centers = {atom.source_id: atom.center for atom in model.atoms}
    checks = []
    for relation in ('same_count', 'different_count'):
        eligible = [
            (source, mouths, match)
            for source, mouths, match in ranked
            if (mouths == match['dfnd_openings']) == (relation == 'same_count')
        ]
        if not eligible:
            continue
        source, mouths, match = eligible[0]
        feature_id = match['feature_id']
        check = dict(
            comparison=relation,
            source_id=source,
            reported_mouths=mouths,
            **match,
            status='unresolved',
        )
        for atom_ids, coordinates in examples[source, feature_id]:
            position = _xyz(coordinates)
            checked = carrier_witness(model, atom_ids, position, centers)
            if checked is None:
                continue
            observed = _position(topo, model, position, backend)
            if observed['feature_id'] != feature_id:
                raise ArithmeticError('The witness does not select its public feature')
            check.update(
                status='certified_point',
                common_carrier=atom_ids,
                position=observed,
            )
            if relation == 'different_count' and match['dfnd_openings']:
                check['hull_openings'] = _hull_opening_checks(
                    topo, model, position, observed['opening_ids']
                )
                if not any(row['direct_exit'] for row in check['hull_openings']):
                    check['detour_exit'] = _try_exit(
                        topo, model, position, observed, backend
                    )
            break
        if relation == 'different_count':
            check['original_mouth_samples'] = _original_mouth_points(
                topo, model, result, source, backend
            )
        checks.append(check)
    return checks


def _original_castp(pdb, parents, case, payload, source_rows):
    bind = not any(row[16:17].strip() or row[26:27].strip() for row in source_rows)
    binding = dict(source_atom_indices=list(range(len(source_rows)))) if bind else {}
    outputs = {}
    for method, directory in (
        ('castp3', 'CASTp_3.0_server'),
        ('castpfold', 'CASTpFold_server'),
    ):
        archive = DATA / directory / f'{case}.zip'
        if not archive.is_file():
            continue
        content = _archive_pdb(archive)
        if content != payload:
            outputs[method] = dict(status='different_pdb')
            continue
        original = tpm.get_provider_output(
            pdb if bind else None,
            method=method,
            backend='files',
            zip_file=archive,
            **binding,
        )
        outputs[method] = dict(
            status='bound_atom_axis' if bind else 'original_labels_only',
            archive_sha256=sha256(archive.read_bytes()).hexdigest(),
            rows=[
                dict(
                    source_id=row.source_id,
                    record_kind=row.record_kind,
                    reported_mouths=(
                        row.measurements['n_mouths'].original_value
                        if 'n_mouths' in row.measurements
                        else None
                    ),
                    atom_role=row.atom_role,
                    atom_indices=row.atom_indices if bind else None,
                    atom_labels=row.atom_labels if not bind else None,
                    support_candidates=support_overlap(
                        row.atom_indices if bind and row.atom_indices else (), parents
                    )[:3],
                )
                for row in original.pockets
            ],
        )
    return outputs


def _fpocket(pdb, topo, model, parents, executable, backend):
    selection = list(map(int, topo.dfnd.network.atom_indices_map))
    result = tpm.get_provider_output(
        pdb,
        method='fpocket',
        backend='cli',
        selection=selection,
        fpocket_cmd=str(executable),
    )
    metadata = result.run.metadata
    if metadata['submitted_atom_indices'] != selection:
        raise ValueError('The original fpocket submission uses a different atom axis')
    (input_pdb,) = [
        content
        for name, content in result.run.artifacts
        if name.startswith('input/') and name.endswith('.pdb')
    ]
    rows = []
    for index, pocket in enumerate(result.pockets):
        geometry = pocket.geometries.get('alpha_spheres')
        positions = geometry.points_nm if geometry is not None else ()
        sample = []
        if index < 3 and positions:
            # One deterministic center per high-ranked pocket, regardless of fit.
            position = _xyz(positions[0])
            sample.append(_position(topo, model, position, backend))
        rows.append(
            dict(
                source_id=pocket.source_id,
                atom_role=pocket.atom_role,
                atom_indices=pocket.atom_indices,
                support_candidates=support_overlap(pocket.atom_indices or (), parents)[
                    :3
                ],
                alpha_sphere_count=len(positions),
                sampled_centers=sample,
            )
        )
    return dict(
        revision=FPOCKET_REVISION,
        executable_sha256=sha256(executable.read_bytes()).hexdigest(),
        submitted_pdb_sha256=sha256(input_pdb).hexdigest(),
        submitted_atom_records_sha256=sha256(
            '\n'.join(atom_axis(input_pdb)).encode()
        ).hexdigest(),
        rows=rows,
    )


def run(case, backend, fpocket, *, expanded=False):
    """Execute a fixed 1.4 Å DFND panel and retain scoped matches by source IDs."""
    from opencastp import analyze  # type: ignore[import-untyped]

    revision = _opencastp_identity()
    archive = DATA / 'CASTpFold_server' / f'{case}.zip'
    payload = _archive_pdb(archive)
    digest = sha256(payload).hexdigest()
    rows = atom_axis(payload)
    with TemporaryDirectory(prefix=f'topomt-providers-{case}-') as folder:
        pdb = Path(folder) / f'{case}.pdb'
        pdb.write_bytes(payload)
        source = msm.convert(pdb, to_form='molsysmt.MolSys', get_missing_bonds=False)
        if msm.get(source, n_atoms=True) != len(rows):
            raise ValueError('MolSysMT changed the length of the archived PDB axis')
        start = perf_counter()
        topo = _capture(pdb, 'all', backend)
        timings = dict(dfnd_s=perf_counter() - start)
        net = topo.dfnd.network
        model = _received_model(topo.dfnd, digest)
        parents = _parents(topo)
        start = perf_counter()
        result = analyze(
            net.atom_coords,
            net.atom_radii,
            atom_indices=net.atom_indices_map,
            length_unit='nm',
            probe_radius=float(model.probe),
            pocket_definition='literature',
            backend='python',
            workers=1,
        )
        timings['opencastp_s'] = perf_counter() - start
        shared, examples = _shared_carriers(
            result.features, result.geometry, topo.dfnd.dfn.region_graph, parents
        )
        start = perf_counter()
        if expanded:
            observations = compare_probe_sites(pdb, topo, model, parents, backend)
            extra = {'probe_site_providers': observations}
        else:
            extra = {
                'certificates': _certify_examples(
                    topo, model, result, shared, examples, backend
                )
            }
        timings['checks_s'] = perf_counter() - start
        castp = _original_castp(pdb, parents, case, payload, rows)
        fpocket_output = (
            _fpocket(pdb, topo, model, parents, fpocket, backend) if fpocket else None
        )
    return dict(
        schema='topomt.benchlab.molecular-providers/2' if expanded else SCHEMA,
        case=case,
        pdb_sha256=digest,
        input_arrays_sha256=arrays_digest(net),
        probe_nm=str(model.probe),
        source_atoms=len(rows),
        selected_atom_ids=list(map(int, net.atom_indices_map)),
        dfnd=parents,
        opencastp=dict(**revision, rows=shared),
        original_castp=castp,
        fpocket=fpocket_output,
        **extra,
    ), timings


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', nargs='?', choices=EXPANDED_CASES)
    parser.add_argument('--expanded', action='store_true')
    parser.add_argument('--inventory', type=Path)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--fpocket', type=Path)
    parser.add_argument('--backend', choices=('rust', 'python'), default='rust')
    args = parser.parse_args()
    if args.inventory is not None:
        print(json.dumps(verify_inventory(args.inventory), sort_keys=True))
    if args.case is not None:
        if not args.expanded and args.case not in CASES:
            parser.error('Use --expanded for the 20-system panel')
        if args.expanded and args.fpocket is None:
            parser.error('The expanded panel requires the original fpocket executable')
        record, timing = run(
            args.case, args.backend, args.fpocket, expanded=args.expanded
        )
        filename = (
            'provider_panel_v2.json.gz' if args.expanded else 'provider_panel_v1.json'
        )
        output = args.output or MOLECULAR / args.case / filename
        if args.output:
            content = (json.dumps(record, indent=2, sort_keys=True) + '\n').encode()
            with output.open('xb') as handle:
                handle.write(
                    gzip.compress(content, mtime=0)
                    if output.suffix == '.gz'
                    else content
                )
        else:
            content = output.read_bytes()
            expected = json.loads(
                gzip.decompress(content) if output.suffix == '.gz' else content
            )
            comparable = json.loads(json.dumps(record))
            # The PDB exporter adds dated metadata. Validate its atom rows instead.
            for receipt in (comparable, expected):
                if receipt['fpocket'] is not None:
                    receipt['fpocket'].pop('submitted_pdb_sha256')
            if comparable != expected:
                raise ArithmeticError('The molecular provider receipt changed')
        print(args.case, json.dumps(timing, sort_keys=True))
