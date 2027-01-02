"""Reproduce a fixed-coordinate comparison on three packaged molecular inputs."""

import argparse
import gzip
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from importlib.resources import files
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from typing import Literal
from zipfile import ZipFile

import molsysmt as msm
import numpy as np

import topomt as tpm
from devtools.benchlab.catalog_topology import _check_public, _received_model
from devtools.benchlab.depression_install import verify_files
from devtools.benchlab.layer_replay import _graphs, _restored
from devtools.benchlab.molecular_mouth_pilot import CASES
from devtools.benchlab.mouth_chart_transfer import charts_for
from devtools.benchlab.protein_shared_faces import _opencastp_comparison
from devtools.benchlab.shell_reference import bracket
from devtools.benchlab.synthetic_inventory import STUDIES
from devtools.reference_validator.model import Model, Tetrahedron, point, record_digest
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import _squared, contains
from topomt import pyunitwizard as puw

SCHEMA = 'topomt.benchlab.static-molecular-panel/1'
OPENCASTP_REVISION = 'a5422a58f834b75d61711a02c2b76d03c849e967'
OPENCASTP_TREE = '06455729307847d11a07b91129262e77ff90920e9df8aea9a7af4e38c971ee29'
MOLECULAR = STUDIES.parent / 'molecular'
PROTEIN_SELECTION = 'molecule_type == "protein"'
Backend = Literal['auto', 'python', 'rust']
Point = tuple[F, F, F]


def clearance(model: Model, path: list[Point]) -> dict:
    """Bound the probe radius on a given point or polyline from all source atoms."""
    if not path:
        raise ValueError('Expected at least one position')
    segments = list(pairwise(path)) or [(path[0], path[0])]
    rows = []
    contact_sign = 1
    for atom in model.atoms:
        distances = [
            _squared(atom.center, a if a == b else _closest(atom.center, a, b))
            for a, b in segments
        ]
        nearest = min(distances)
        threshold = (atom.radius + model.probe) ** 2
        sign = (nearest > threshold) - (nearest < threshold)
        contact_sign = min(sign, contact_sign)
        rows.append((atom.source_id, *bracket(nearest, atom.radius)))
    lower = min(lo for _, lo, _ in rows)
    upper = min(hi for _, _, hi in rows)
    return dict(
        fit={-1: 'overlap', 0: 'tangent', 1: 'free'}[contact_sign],
        limit_A=[lower, upper],
        limiting_candidates=[i for i, lo, _ in rows if lo <= upper],
        segments=len(segments) if len(path) > 1 else 0,
    )


def support_overlap(original: tuple[int, ...], parents: list[dict]) -> list[dict]:
    """Compare original atom membership with DFND carrier membership by source ID."""
    ids = set(original)
    rows = []
    for parent in parents:
        support = set(parent['support_atom_indices'])
        overlap = len(ids & support)
        if overlap:
            rows.append(
                dict(
                    feature_id=parent['feature_id'],
                    common_atoms=overlap,
                    union_atoms=len(ids | support),
                ),
            )
    return sorted(rows, key=lambda r: (-r['common_atoms'], r['feature_id']))


def _opencastp_identity() -> dict:
    import opencastp  # type: ignore[import-untyped]

    package = Path(opencastp.__file__).resolve().parent
    digest = sha256()
    for path in sorted(package.rglob('*')):
        if path.is_file() and '__pycache__' not in path.parts:
            digest.update(
                path.relative_to(package).as_posix().encode()
                + b'\0'
                + sha256(path.read_bytes()).digest()
            )
    value = digest.hexdigest()
    if value != OPENCASTP_TREE:
        raise ValueError('Replay requires the pinned OpenCASTp source export')
    return dict(revision=OPENCASTP_REVISION, package_tree_sha256=value)


def _read_pilot(case: str) -> dict:
    folder = MOLECULAR / case
    path = folder / ('mouth_pilot.json.gz' if case == '2pk4' else 'mouth_pilot.json')
    content = path.read_bytes()
    return json.loads(gzip.decompress(content) if path.suffix == '.gz' else content)


def arrays_digest(net) -> str:
    """Bind ordered source indices, nm coordinates and radii to a byte digest."""
    digest = sha256()
    for array, dtype in (
        (net.atom_indices_map, '<i8'),
        (net.atom_coords, '<f8'),
        (net.atom_radii, '<f8'),
    ):
        digest.update(np.ascontiguousarray(array, dtype=dtype).tobytes())
    return digest.hexdigest()


def _capture(
    path: Path, selection: str, backend: Backend, radius=1.4
) -> tpm.Topography:
    return tpm.get_topography(
        str(path),
        method='dfnd',
        selection=selection,
        structure_indices=0,
        hydrogen_policy='exclude',
        probe_radius=puw.quantity(radius, 'angstroms'),
        connectivity_policy='shared_faces',
        dry_adjacency='face',
        min_size=0,
        backend=backend,
        workers=1,
    )


def _parents(topo: tpm.Topography) -> list[dict]:
    graph = topo.dfnd.dfn.region_graph
    _check_public(topo, graph)
    by_key = {f.component_key: f for f in topo.values() if f.feature_type != 'mouth'}
    return [
        dict(
            feature_id=feature.feature_id,
            family=feature.feature_type,
            component_id=component['id'],
            opening_ids=component['opening_ids'],
            mouth_ids=sorted(
                f.feature_id for f in topo.children_of(feature.feature_id)
            ),
            support_atom_indices=sorted(map(int, feature.atom_indices)),
        )
        for component in graph['components']
        for feature in [by_key[component['component_key']]]
    ]


def _position(topo: tpm.Topography, model: Model, p: Point, backend: Backend) -> dict:
    ref = clearance(model, [p])
    report = topo.get_probe_access_profile(puw.quantity(list(p), 'nm'), backend=backend)
    (obs,) = report['samples']
    if (
        report['position_nm'] != list(map(str, p))
        or ref['fit'] != obs['fit']
        or not obs['from_capture']
    ):
        raise ArithmeticError('The atlas and the all-atom point check differ')
    return dict(
        **ref,
        position_nm=report['position_nm'],
        hull=report['hull'],
        feature_id=obs['feature_id'],
        component_id=obs['component_id'],
        access=obs['access'],
        opening_ids=sorted(obs['openings'] or {}),
    )


def _xyz(values) -> Point:
    return point([F(x) for x in values])


def _box_control(
    topo: tpm.Topography,
    model: Model,
    pilot: dict,
    backend: Backend,
) -> dict:
    (external,) = pilot['external_comparison']
    if pilot['system'] == '1crn':
        (row,) = external['registered_witnesses']
        p = _xyz(row['location']['anchor_nm'])
        coords = {a.source_id: a.center for a in model.atoms}
        carrier = Tetrahedron(tuple(coords[i] for i in row['carrier']))
        observed = _position(topo, model, p, backend)
        if not contains(carrier, p) or observed['access'] != 'enclosed':
            raise ArithmeticError('The common 1CRN void witness changed')
        return dict(
            provider_feature=external['feature'],
            carrier=row['carrier'],
            points=[observed],
        )

    routes = external['mouth_witness_passage']
    anchors = list(map(_xyz, routes['anchors_nm']))
    found = [_position(topo, model, p, backend) for p in anchors]
    opening = routes['common_hull_patch']['id']
    if any(r['access'] != 'open' or r['opening_ids'] != [opening] for r in found):
        raise ArithmeticError('The 2LYZ points lost their common hull opening')
    if len({r['feature_id'] for r in found}) != 1:
        raise ArithmeticError('The internal mouth witnesses have different owners')
    chord = clearance(model, anchors)
    detour = clearance(model, list(map(_xyz, routes['interior_detour_nm'])))
    exits = [
        clearance(model, list(map(_xyz, r['checked_polyline_nm'])))
        for r in routes['common_hull_patch']['paths']
    ]
    if chord['fit'] != 'overlap' or any(r['fit'] != 'free' for r in (detour, *exits)):
        raise ArithmeticError('The independent clearance of the 2LYZ paths changed')
    return dict(
        provider_feature=external['feature'],
        points=found,
        direct_chord=chord,
        interior_detour=detour,
        routes_to_hull=exits,
    )


def _roles(topo: tpm.Topography, fid: str) -> dict:
    roles = topo.get_feature_atom_contacts(fid)
    support = roles['support_atom_indices']
    wall = roles['wall_atom_indices']
    contactable = roles['contactable_atom_indices']
    if set(support) != set(topo[fid].atom_indices) or not set(wall) <= set(contactable):
        raise ArithmeticError('Contact attribution lost the original atom support')
    measure = topo.get_feature_center_volume(fid)
    interval = [float(puw.get_value(v, to_unit='nm**3')) for v in measure['interval']]
    return dict(
        feature_id=fid,
        support_atom_indices=support,
        wall_atom_indices=wall,
        contactable_atom_indices=contactable,
        volume=dict(
            method=measure['method'], status=measure['status'], interval_nm3=interval
        ),
    )


def _archive_castp(
    pdb: Path, archive: Path, mapping: list[int], parents: list[dict]
) -> dict:
    source = msm.convert(pdb, to_form='molsysmt.MolSys', get_missing_bonds=False)
    original = tpm.get_provider_output(
        source,
        method='castp',
        backend='files',
        zip_file=archive,
        provider_server='castp3',
        source_atom_indices=mapping,
    )
    rows = []
    for feature in original.pockets:
        if feature.atom_indices is None:
            raise ArithmeticError('Original CASTp pocket lost its bound atom indices')
        rows.append(
            dict(
                source_id=feature.source_id,
                original_kind=feature.record_kind,
                atom_role=feature.atom_role,
                atom_indices=list(feature.atom_indices),
                shared_support=support_overlap(feature.atom_indices, parents),
            )
        )
    return dict(
        archive_sha256=sha256(archive.read_bytes()).hexdigest(),
        mapped_atom_count=len(mapping),
        features=rows,
    )


def _opening_charts(topo: tpm.Topography, pilot: dict) -> list[dict]:
    rows = [
        dict(
            feature_id=entry['feature_id'],
            hull_planes={
                oid: len(charts)
                for oid, charts in charts_for(topo, entry['feature_id']).items()
            },
        )
        for entry in pilot['charts']
    ]
    expected = [
        dict(
            feature_id=row['feature_id'],
            hull_planes={
                int(oid): len(charts) for oid, charts in row['openings'].items()
            },
        )
        for row in pilot['charts']
    ]
    if rows != expected:
        raise ArithmeticError('A 2PK4 opening changed its hull-plane groups')
    return rows


def _opening_examples(topo: tpm.Topography, charts: list[dict]) -> list[dict]:
    """Measure summed free area on the largest chart set and a planar control."""
    ordered = sorted(
        (max(row['hull_planes'].values()), row['feature_id']) for row in charts
    )
    answers = []
    for count, fid in (ordered[-1], ordered[0]):
        report = topo.get_feature_opening_areas(fid)
        ((oid, opening),) = report['openings'].items()

        def bounds(row):
            return [
                float(puw.get_value(value, to_unit='nm**2'))
                for value in row['interval']
            ]

        total = bounds(report)
        patches = [bounds(r) for r in report['patches'].values()]
        if (
            total != bounds(opening)
            or set(opening['patch_ids']) != set(report['patches'])
            or sum(F(r[0]) for r in patches) > F(total[1])
            or sum(F(r[1]) for r in patches) < F(total[0])
        ):
            raise ArithmeticError('Opening area and patch areas do not reconcile')
        answers.append(
            dict(
                feature_id=fid,
                opening_id=oid,
                mouth_id=opening['mouth_id'],
                hull_planes=count,
                patches=len(patches),
                method=report['method'],
                status=report['status'],
                interval_nm2=total,
            )
        )
    return answers


def _ligand_controls(
    pdb: Path,
    full: Model,
    backend: Backend,
) -> tuple[dict, dict]:
    # The source atom index is the ordered PDB coordinate row. Certify that
    # the same numbers attach to receptor atoms in each filtered capture.
    lines = [
        line
        for line in pdb.read_text().splitlines()
        if line.startswith(('ATOM  ', 'HETATM'))
    ]
    by_atom = {a.source_id: a for a in full.atoms}
    ids = [
        i
        for i, line in enumerate(lines)
        if line[:6] == 'HETATM' and line[17:20] == 'ACA'
    ]
    if len(ids) != 9 or not by_atom.keys() >= set(ids):
        raise ValueError('Expected all nine deposited ACA coordinates')
    cuts: list[dict] = []
    elapsed = {}
    for radius in (1.0, 1.4):
        start = perf_counter()
        topo = _capture(pdb, PROTEIN_SELECTION, backend, radius)
        elapsed[str(radius)] = perf_counter() - start
        model = _received_model(topo.dfnd, full.source_sha256)
        selected = {a.source_id for a in model.atoms}
        if selected & set(ids) or any(a != by_atom[a.source_id] for a in model.atoms):
            raise ArithmeticError(
                'Receptor preparation lost source coordinate identity'
            )
        rows = [
            dict(
                source_atom_index=i,
                atom_name=lines[i][12:16].strip(),
                **_position(topo, model, by_atom[i].center, backend),
            )
            for i in ids
        ]
        cuts.append(
            dict(
                probe_A=radius,
                retained_atoms=len(selected),
                input_arrays_sha256=arrays_digest(topo.dfnd.network),
                fits=dict(Counter(r['fit'] for r in rows)),
                access=dict(Counter(r['access'] for r in rows)),
                positions=rows,
            )
        )
    if cuts[0]['input_arrays_sha256'] != cuts[1]['input_arrays_sha256']:
        raise ArithmeticError('The receptor atom model changed across the probe sweep')
    if any(
        b['fit'] == 'free' and a['fit'] != 'free'
        for a, b in zip(cuts[0]['positions'], cuts[1]['positions'], strict=True)
    ):
        raise ArithmeticError('Free space grew at a larger probe')
    return dict(residue_name='ACA', source_atom_indices=ids, cuts=cuts), elapsed


def run(
    case: str,
    *,
    backend: Backend = 'rust',
    target: Path | None = None,
) -> tuple[dict, dict]:
    """Return deterministic observations and separate single-process timings."""
    if not __debug__:
        raise RuntimeError('The molecular checks require Python assertions')
    revision = _opencastp_identity()
    archive_dir, expected_sha, selection, atom_count = CASES[case]
    pilot = _read_pilot(case)
    path = files('topomt.data').joinpath(archive_dir, f'{case}.zip')
    archive_data = path.read_bytes()
    archive_sha = sha256(archive_data).hexdigest()
    if target is not None:
        from topomt_dfnd_rust import _dfn_clip

        verify_files(
            target,
            Path(tpm.__file__),
            Path(_dfn_clip.__file__),
            Path(str(path)),
            archive_sha,
        )
    with TemporaryDirectory(prefix='topomt-molecular-panel-') as folder:
        archive = Path(folder) / f'{case}.zip'
        archive.write_bytes(archive_data)
        with ZipFile(archive) as saved:
            source = saved.read(f'{case}.pdb')
        if sha256(source).hexdigest() != expected_sha:
            raise ValueError('Archived protein PDB changed')
        pdb = Path(folder) / f'{case}.pdb'
        pdb.write_bytes(source)
        start = perf_counter()
        topo = _capture(pdb, selection, backend)
        timing: dict[str, float | dict] = dict(dfnd_s=perf_counter() - start)
        net = topo.dfnd.network
        model = _received_model(topo.dfnd, expected_sha)
        arrays = arrays_digest(net)
        if arrays != pilot['input_arrays_sha256'] or len(model.atoms) != atom_count:
            raise ArithmeticError('The archived preparation was not reproduced')
        parents = _parents(topo)
        saved = _restored(topo)
        if _parents(saved) != parents:
            raise ArithmeticError('Readback changed the parent or mouth identity')
        compare = _opencastp_comparison(
            net, topo.dfnd.dfn.region_graph, float(model.probe)
        )
        timing['opencastp_s'] = compare.pop('seconds')
        observations = dict(
            schema=SCHEMA,
            case=case,
            archive_sha256=archive_sha,
            pdb_sha256=expected_sha,
            input_arrays_sha256=arrays,
            selection=selection,
            structure_index=0,
            hydrogen_policy='exclude',
            probe_nm=str(model.probe),
            selected_atoms=atom_count,
            radii_nm=sorted({str(a.radius) for a in model.atoms}),
            parents=parents,
            **_graphs(topo),
            opencastp=dict(**revision, **compare),
        )
        if case == '2pk4':
            observations['archived_castp'] = _archive_castp(
                pdb, archive, list(map(int, net.atom_indices_map)), parents
            )
            charts = _opening_charts(topo, pilot)
            observations['opening_charts'] = charts
            start = perf_counter()
            observations['opening_examples'] = _opening_examples(topo, charts)
            timing['opening_areas_s'] = perf_counter() - start
            observations['ligand'], timing['ligand_capture_s'] = _ligand_controls(
                pdb, model, backend
            )
        else:
            control = _box_control(topo, model, pilot, backend)
            if _box_control(saved, model, pilot, backend) != control:
                raise ArithmeticError('Readback changed a fixed molecular anchor')
            observations['anchor_control'] = control
            start = perf_counter()
            observations['atom_roles'] = _roles(
                topo, control['points'][0]['feature_id']
            )
            timing['roles_and_volume_s'] = perf_counter() - start
    return observations, timing


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('--backend', choices=('auto', 'python', 'rust'), default='rust')
    parser.add_argument('--output', type=Path)
    parser.add_argument('--installed', type=Path)
    args = parser.parse_args()
    if args.output and (args.output.exists() or args.installed is not None):
        parser.error('Use a fresh destination')
    if args.installed is not None and args.backend != 'rust':
        parser.error('The installed check requires the stock Rust backend')
    result, timings = run(args.case, backend=args.backend, target=args.installed)
    if args.output:
        with args.output.open('x') as handle:
            json.dump(result, handle, indent=2, sort_keys=True)
            handle.write('\n')
    else:
        receipt = MOLECULAR / args.case / 'static_panel_v1.json'
        if record_digest(result) != record_digest(json.loads(receipt.read_text())):
            raise ArithmeticError('Molecular receipt changed')
    print(args.case, record_digest(result), json.dumps(timings, sort_keys=True))
