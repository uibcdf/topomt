"""Qualify dry relief and participant geometry on nine original BenchLab inputs."""

import argparse
import json
from collections import defaultdict, deque
from dataclasses import replace
from fractions import Fraction as F
from itertools import pairwise, product
from pathlib import Path
from typing import Literal

import topomt as tpm
from devtools.benchlab.catalog_topology import _received_model, run_pdb
from devtools.benchlab.depression_install import geometry_key, verify_files
from devtools.benchlab.depression_replay import dry_check
from devtools.benchlab.depression_sections import models
from devtools.benchlab.layer_reference import certify, domain
from devtools.benchlab.layer_replay import _receive, _restored
from devtools.benchlab.shell_reference import probe_nm
from devtools.benchlab.synthetic_inventory import CATALOG, STUDIES
from devtools.benchlab.synthetic_profiles import RECORD
from devtools.reference_validator.model import Model, Tetrahedron, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.geometry import _squared, point_is_free
from devtools.reference_validator.verify.polytope import _cross, _det
from devtools.reference_validator.verify.power_cells import check
from topomt import pyunitwizard as puw

SPIKES = ('tetrahedron_spike', 'tetrahedron_spike_2')
GROUP_SIZES = {
    'two_blocks_fused': (125, 125),
    'two_blocks_interface': (125, 125),
    'two_blocks_interface_slabs': (50, 50),
    'two_blocks_interface_wide_gap': (125, 125),
    'three_blocks_interface': (64, 64, 64),
    'interface_pocket': (200, 200),
    'interface_pocket_open': (198, 198),
}
CASES = (*SPIKES, *GROUP_SIZES)
SCHEMA = 'topomt.benchlab.catalogue-relief-interfaces/1'
CONTACT_CASES = ('interface_pocket', 'interface_pocket_open')
Backend = Literal['auto', 'rust', 'python']


def models_for(case: str, catalogue: Path = CATALOG) -> tuple[Model, Model]:
    """Bind the frozen decimal PDB and the exact received binary64 model."""
    if case not in CASES:
        raise ValueError('Unknown relief or interface study')
    row = json.loads(RECORD.read_text())['sources'][case]
    return models(catalogue / f'{case}.pdb', row['sha256'])


def tip_geometry(model: Model) -> dict:
    """Prove planar retained support and locate a free interior point by construction."""
    a, b, c, tip = [s.center for s in model.atoms]
    if not a[2] == b[2] == c[2] == 0 < tip[2]:
        raise ValueError('Expected one raised tip over a planar base')
    ab = point([y - x for x, y in zip(a, b, strict=True)])
    ac = point([y - x for x, y in zip(a, c, strict=True)])
    at = point([y - x for x, y in zip(a, tip, strict=True)])
    normal = _cross(ab, ac)
    signed_area_twice = normal[2]
    if not signed_area_twice:
        raise ValueError('Degenerate base triangle')
    beta = _cross(at, ac)[2] / signed_area_twice
    gamma = _cross(ab, at)[2] / signed_area_twice
    projection = (1 - beta - gamma, beta, gamma)
    if min(projection) <= 0:
        raise ValueError('The tip projects outside the base interior')
    middle = point([(sum(row[:3]) / 3 + row[3]) / 2 for row in zip(a, b, c, tip)])
    return dict(
        tip=model.atoms[-1].source_id,
        retained_rank=2,
        base_area_nm2=str(abs(signed_area_twice) / 2),
        tip_height_nm=str(tip[2]),
        center_hull_volume_nm3=str(abs(_det(ab, ac, at)) / 6),
        projection_barycentric=list(map(str, projection)),
        interior_point_nm=list(map(str, middle)),
        interior_clear_at_nominal_probe=point_is_free(model, middle),
    )


def participant_groups(case: str, model: Model) -> list[list[int]]:
    """Recover the builder's discrete blocks by strictly separated x bands."""
    cuts = (F('-0.8'), F('0.8')) if len(GROUP_SIZES[case]) == 3 else (F(0),)
    groups: list[list[int]] = [[] for _ in GROUP_SIZES[case]]
    for atom in model.atoms:
        x = atom.center[0]
        if x in cuts:
            raise ValueError('Participant assignment is ambiguous')
        groups[sum(x > cut for cut in cuts)].append(atom.source_id)
    if tuple(map(len, groups)) != GROUP_SIZES[case]:
        raise ValueError('Frozen participant counts changed')
    return groups


def gap_observations(model: Model, groups: list[list[int]]) -> list[dict]:
    """Find an exact closest pair and a central gap landmark for adjacent blocks."""
    sites = {a.source_id: a for a in model.atoms}
    rows = []
    for i, (left, right) in enumerate(pairwise(groups)):
        d2, a, b = min(
            (_squared(sites[a].center, sites[b].center), a, b)
            for a, b in product(left, right)
        )
        low = max(sites[a].center[0] for a in left)
        high = min(sites[b].center[0] for b in right)
        if low >= high:
            raise ValueError('Participant x bands overlap')
        r = sites[a].radius + sites[b].radius
        rows.append(
            dict(
                participants=[i, i + 1],
                closest_pair=[a, b],
                closest_distance_squared_nm2=str(d2),
                x_band_gap_nm=str(high - low),
                vdw_overlap=d2 < r**2,
                expanded_overlap=d2 < (r + 2 * model.probe) ** 2,
                uniformly_free_midplane=high - low
                > 2 * max(sites[k].radius + model.probe for k in left + right)
                if len(groups) == 2
                else None,
                landmark_nm=[str((low + high) / 2), '0', '0'],
            )
        )
    return rows


def dry_cover(model: Model, support: tuple[int, ...]) -> dict | None:
    """Certify a tetrahedron using a small subset of the original obstacles."""
    sites = {a.source_id: a for a in model.atoms}
    vertices = tuple(sites[i].center for i in support)
    hull = Tetrahedron(vertices)
    center = point([sum(axis) / 4 for axis in zip(*vertices, strict=True)])
    nearby = sorted(
        (i for i in sites if i not in support),
        key=lambda i: (_squared(sites[i].center, center), i),
    )
    for extra in ((), nearby[:12]) if nearby else ((),):
        ids = sorted([*support, *extra])
        trial = replace(model, atoms=tuple(sites[i] for i in ids), domain=hull)
        proof = topology_certificate(trial)
        checked = check(trial, proof)
        if checked['topology_complete'] and not checked['regions']:
            # Obstruction by this subset proves obstruction by the full input.
            return dict(
                support=list(support), obstacles=ids, proof_sha256=record_digest(proof)
            )
    return None


def _shortest_bridge(
    bank: dict, left: list[int], right: list[int]
) -> list[tuple[int, ...]]:
    cores = {
        side: {
            i
            for i, support in bank['cells_by_id'].items()
            if set(support) <= set(group)
        }
        for side, group in (('left', left), ('right', right))
    }
    if not cores['left'] or not cores['right']:
        return []
    neighbors = defaultdict(list)
    for edge in bank['dry_edges']:
        a, b = (edge[f'{end}_tetrahedron_id'] for end in ('source', 'target'))
        neighbors[a].append(b)
        neighbors[b].append(a)
    queue = deque(sorted(cores['left']))
    previous: dict[int, int | None] = {i: None for i in queue}
    while queue:
        i = queue.popleft()
        if i in cores['right']:
            path = []
            node: int | None = i
            while node is not None:
                path.append(bank['cells_by_id'][node])
                node = previous[node]
            return path[::-1]
        for j in sorted(neighbors[i]):
            if j not in previous:
                previous[j] = i
                queue.append(j)
    raise ArithmeticError('A dry bank has disconnected source-side cores')


def _bridge_evidence(
    topo: tpm.Topography, model: Model, groups: list[list[int]]
) -> list:
    graph = topo.dfnd.dfn.region_graph
    cells = {
        c['tetrahedron_id']: tuple(sorted(c['atom_indices'])) for c in graph['cells']
    }
    answers = []
    for bank in topo.dfnd.dfn.components.dry:
        raw = bank.raw_record
        by_id = {i: cells[i] for i in raw['tetrahedron_indices']}
        for k, (left, right) in enumerate(pairwise(groups)):
            path = _shortest_bridge(
                dict(cells_by_id=by_id, dry_edges=raw['dry_edges']),
                left,
                right,
            )
            if not path:
                continue
            if any(len(set(a).intersection(b)) != 3 for a, b in pairwise(path)):
                raise ArithmeticError('The path lacks a shared triangular face')
            covers = [dry_cover(model, support) for support in path]
            answers.append(
                dict(
                    participants=[k, k + 1],
                    support=[list(p) for p in path],
                    fully_certified=all(r is not None for r in covers),
                    covers=covers,
                )
            )
    return answers


def reference(case: str, catalogue: Path = CATALOG) -> dict:
    """Check complete free topology and independent construction landmarks."""
    decimal, numeric = models_for(case, catalogue)
    geometry: dict
    probes: tuple[float, ...]
    if case in SPIKES:
        geometry = {
            key: tip_geometry(m)
            for key, m in (('decimal', decimal), ('received', numeric))
        }
        positions = [geometry['received']['interior_point_nm']]
        probes = (1.4, 4.0)
        groups: list[list[int]] = []
    else:
        groups = participant_groups(case, decimal)
        if participant_groups(case, numeric) != groups:
            raise ValueError('Unit conversion changed the participant groups')
        geometry = {
            key: gap_observations(m, groups)
            for key, m in (('decimal', decimal), ('received', numeric))
        }
        positions = [r['landmark_nm'] for r in geometry['received']]
        if case in CONTACT_CASES:
            positions.extend([['0', '0', z] for z in ('0', '0.32', '0.56')])
        probes = (1.4,)
    cuts = [
        dict(
            probe_A=r,
            **certify(
                replace(numeric, probe=probe_nm(numeric, r)),
                positions=tuple(point(list(map(F, p))) for p in positions),
            ),
        )
        for r in probes
    ]
    return dict(
        schema=SCHEMA,
        case=case,
        pdb_sha256=numeric.source_sha256,
        geometry=geometry,
        groups=groups,
        cuts=cuts,
    )


def _mixed_banks(topo: tpm.Topography, groups: list[list[int]]) -> list[dict]:
    group_of = {a: i for i, group in enumerate(groups) for a in group}
    return [
        dict(
            cells=len(bank.raw_record['tetrahedron_support']),
            per_participant=[
                len(set(bank.raw_record['atom_indices']) & set(g)) for g in groups
            ],
            mixed_cells=sum(
                len({group_of[a] for a in support}) > 1
                for support in bank.raw_record['tetrahedron_support']
            ),
        )
        for bank in topo.dfnd.dfn.components.dry
    ]


def _associations(topo: tpm.Topography, groups: list[list[int]]) -> list[dict]:
    selections = [f'atom_index in {group}' for group in groups]
    features = topo.to_records()
    ids = []
    for a, b in pairwise(selections):
        key = topo.declare_interface(a, b)
        if topo.declare_interface(b, a) != key:
            raise ArithmeticError('Participant order changed the declaration')
        ids.append(key)
    saved = _restored(topo)
    rows = []
    for key, pair in zip(ids, pairwise(groups), strict=True):
        association = topo.get_interface_association(key)
        if [p.atom_indices for p in association.participants] != list(map(tuple, pair)):
            raise ArithmeticError(
                'Declaration changed the original participant indices'
            )
        if saved.get_interface_association(key) != association:
            raise ArithmeticError('Declaration changed after readback')
        rows.append(
            dict(participant_sizes=list(map(len, pair)), origin=association.origin)
        )
    if topo.to_records() != features:
        raise ArithmeticError('Declaring participants changed a topographic feature')
    return rows


def _relief_status(path: Path, cut: dict, backend: Backend, topo, model) -> dict:
    spatial = tpm.get_topography(
        str(path),
        method='dfnd',
        probe_radius=puw.quantity(cut['probe_A'], 'angstroms'),
        min_size=0,
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
        workers=1,
        backend=backend,
    )
    graph = spatial.dfnd.dfn.region_graph
    if geometry_key(graph) != geometry_key(topo.dfnd.dfn.region_graph):
        raise ArithmeticError('Switching dry adjacency changed the wet geometry')
    if _received_model(spatial.dfnd, model.source_sha256) != model:
        raise ArithmeticError('Switching dry adjacency changed the input model')
    dry = dry_check(
        graph['cells'],
        [c.raw_record for c in spatial.dfnd.dfn.components.dry],
        'positive_area',
    )
    before = spatial.to_records()
    discovered = spatial.discover_dry_reliefs(axis='z')
    if discovered.status != 'unsupported_geometry' or discovered.candidates:
        raise ArithmeticError('The planar retained reference qualified for relief')
    try:
        spatial.evaluate_dry_relief([3], axis='z')
    except ValueError as exc:
        if 'full-dimensional reference' not in str(exc):
            raise
    else:
        raise ArithmeticError('Explicit evaluation accepted a three-site reference')
    if spatial.to_records() != before:
        raise ArithmeticError('An unqualified relief altered the feature registry')
    return dict(
        discovery=discovered.status,
        explicit='retained_reference_rank_2',
        dry=dry,
    )


def replay(
    record: dict,
    *,
    backend: Backend = 'auto',
    target: Path | None = None,
) -> list[dict]:
    """Verify every region, then read all associated participant declarations."""
    if not __debug__:
        raise RuntimeError('The catalogue checks require Python assertions')
    case = record['case']
    catalog = CATALOG if target is None else target.resolve() / 'topomt/data/synthetic'
    pdb = catalog / f'{case}.pdb'
    if target is not None:
        from topomt_dfnd_rust import _dfn_clip

        verify_files(
            target,
            Path(tpm.__file__),
            Path(_dfn_clip.__file__),
            pdb,
            record['pdb_sha256'],
        )
    decimal, numeric = models_for(case, catalog)
    expected_probes = (1.4, 4.0) if case in SPIKES else (1.4,)
    if (
        record['schema'] != SCHEMA
        or record['pdb_sha256'] != numeric.source_sha256
        or tuple(c['probe_A'] for c in record['cuts']) != expected_probes
        or record['groups']
        != ([] if case in SPIKES else participant_groups(case, decimal))
    ):
        raise ValueError('Changed relief or interface receipt')
    results = []
    for cut in record['cuts']:
        probe = cut['probe_A']
        model = replace(numeric, probe=probe_nm(numeric, probe))
        hull = domain(model)
        if (
            model.digest != cut['input_box_model_sha256']
            or hull.digest != cut['hull_sha256']
            or str(model.probe) != cut['probe_nm']
        ):
            raise ValueError('Changed steric model or checked hull')
        topo = run_pdb(pdb, probe, backend=backend)
        row = _receive(topo, cut, model, hull, backend, [])
        if case in SPIKES:
            row['relief'] = _relief_status(pdb, cut, backend, topo, model)
        else:
            groups = record['groups']
            row['banks'] = _mixed_banks(topo, groups)
            row['bridge_paths'] = _bridge_evidence(topo, model, groups)
            if any(
                r['uniformly_free_midplane'] for r in record['geometry']['received']
            ):
                if any(b['mixed_cells'] for b in row['banks']):
                    raise ArithmeticError(
                        'A dry carrier crosses a certified free plane'
                    )
            for parent, region in zip(row['parents'], cut['regions'], strict=True):
                component = topo.dfnd.dfn.region_graph['components'][
                    parent['component_id'] - 1
                ]
                wet = topo.dfnd.dfn.components.get_component_by_key(
                    component['component_key']
                )
                parent['native_bank_interface'] = wet.is_interface
                parent['participant_wall_counts'] = [
                    len(set(g).intersection(region['wall_sites'])) for g in groups
                ]
            row['associations'] = _associations(topo, groups)
        results.append(row)
    return results


def read(case: str) -> dict:
    """Load a frozen source receipt by catalogue identifier."""
    if case not in CASES:
        raise ValueError('Unknown relief or interface study')
    row = json.loads((STUDIES / case / 'reference_v1.json').read_text())
    if row['case'] != case or row['schema'] != SCHEMA:
        raise ValueError('Wrong catalogue receipt')
    return row


def central_contacts(
    record: dict,
    *,
    backend: Backend = 'auto',
    catalogue: Path = CATALOG,
) -> dict:
    """Check both participant walls on the exact origin owner."""
    case = record['case']
    if case not in CONTACT_CASES:
        raise ValueError('The contact trial requires one of the paired cavities')
    (cut,) = record['cuts']
    (mark,) = [r for r in cut['landmarks'] if r['position_nm'] == ['0', '0', '0']]
    if mark['state'] != 'free':
        raise ArithmeticError('The reference origin has no wet owner')
    region = cut['regions'][mark['region']]
    topo = run_pdb(catalogue / f'{case}.pdb', cut['probe_A'], backend=backend)
    access = topo.get_probe_access_profile(
        puw.quantity([0, 0, 0], 'nm'), backend=backend
    )
    (sample,) = access['samples']
    fid = sample['feature_id']
    if not fid or sample['access'] != ('open' if region['openings'] else 'enclosed'):
        raise ArithmeticError('The origin lost its certified parent')
    roles = topo.get_feature_atom_contacts(fid)
    wall = roles['wall_atom_indices']
    support = roles['support_atom_indices']
    contactable = roles['contactable_atom_indices']
    if (
        set(wall) != set(region['wall_sites'])
        or set(support) != set(topo[fid].atom_indices)
        or not set(wall) <= set(contactable)
    ):
        raise ArithmeticError('The public atom roles disagree with the reference')
    return dict(
        case=case,
        feature_id=fid,
        probe_A=cut['probe_A'],
        roles_by_participant={
            name: [sorted(set(g).intersection(ids)) for g in record['groups']]
            for name, ids in (
                ('support', support),
                ('wall', wall),
                ('contactable', contactable),
            )
        },
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('--backend', choices=('auto', 'python', 'rust'), default='auto')
    parser.add_argument('--output', type=Path)
    parser.add_argument('--installed', type=Path)
    parser.add_argument('--contacts', action='store_true')
    args = parser.parse_args()
    if args.output and (args.installed or args.output.exists()):
        parser.error('Use a new output file when generating source observations')
    if args.contacts and (args.output or args.case not in CONTACT_CASES):
        parser.error('Use contacts when replaying a frozen cavity receipt')
    row = reference(args.case) if args.output else read(args.case)
    result = replay(row, backend=args.backend, target=args.installed)
    if args.output:
        row['observed'] = result
        args.output.write_text(json.dumps(row, indent=2, sort_keys=True) + '\n')
    elif result != row['observed']:
        raise ArithmeticError('Archived observation changed')
    if args.contacts:
        catalog = (
            CATALOG
            if args.installed is None
            else (args.installed.resolve() / 'topomt/data/synthetic')
        )
        checked = central_contacts(row, backend=args.backend, catalogue=catalog)
        expected = json.loads((STUDIES / args.case / 'contacts_v1.json').read_text())
        if checked != expected:
            raise ArithmeticError('Archived wall and contact roles changed')
        print(checked['feature_id'], 'verified source atom roles on both participants')
    print(args.case, record_digest(row))
    for sample in result:
        print(
            sample['probe_A'],
            sample['public_families'],
            sample['openings'],
            sample['dry']['cells'],
            sample['dry']['components'],
        )
