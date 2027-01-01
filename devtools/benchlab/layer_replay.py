"""Match each checked free region and its entrances to a strict public result."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path
from typing import Literal

import topomt as tpm
from devtools.benchlab.catalog_topology import (
    _check_public,
    _received_model,
    inspect,
    run_pdb,
)
from devtools.benchlab.depression_install import verify_files
from devtools.benchlab.depression_replay import dry_check
from devtools.benchlab.layer_positions import check_cage, landmarks, septum
from devtools.benchlab.layer_reference import (
    HULL,
    LOCAL_SCHEMA,
    POWER,
    PROBES,
    SCHEMA,
    domain,
    local_reference,
    source,
)
from devtools.benchlab.shell_reference import probe_nm
from devtools.benchlab.shell_replay import _sample
from devtools.benchlab.synthetic_inventory import CATALOG, STUDIES
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import record_digest
from devtools.reference_validator.power_contracts import domain_planes
from topomt.dfnd.identity import _digest


def match(rows: list[dict], components: list[dict]) -> None:
    """Require a bijection to registered parents with exactly their own exits."""
    by_id = {r['id']: sorted(r['opening_ids']) for r in components}
    if (
        len(rows) != len(components)
        or len({r['feature_id'] for r in rows}) != len(rows)
        or any(not r['feature_id'] for r in rows)
        or sorted(r['component_id'] for r in rows) != sorted(by_id)
    ):
        raise ArithmeticError('No bijection from reference regions to public parents')
    if any(sorted(r['opening_ids']) != by_id[r['component_id']] for r in rows):
        raise ArithmeticError('An opening did not map to its physical owner')


def check_separation(case: str, rows: list[dict]) -> None:
    """Keep independently separated positions in distinct public parents."""
    indices = {'onion_shells_3': (0, 1, 2), 'two_chambers_septum': (0, 2)}.get(case, ())
    for field in ('component_id', 'feature_id'):
        ids = {rows[i][field] for i in indices}
        if None in ids or len(ids) != len(indices):
            raise ArithmeticError('Free landmarks merged through a proved separator')


def check_landmark(landmark: dict, hit: dict, rows: list[dict]) -> None:
    """Compare an independent construction point with its assigned public ID."""
    if landmark['state'] == 'free':
        owner = rows[landmark['region']]
        if hit['fit'] != 'free' or any(
            hit[k] != owner[k] for k in ('component_id', 'feature_id')
        ):
            raise ArithmeticError('Wrong owner at a free landmark')
    elif (
        hit['component_id'] is not None
        or hit['feature_id'] is not None
        or (landmark['state'] == 'blocked' and hit['fit'] not in ('overlap', 'contact'))
        or hit['access']
        != {'outside_domain': 'outside', 'blocked': 'excluded'}[landmark['state']]
    ):
        raise ArithmeticError('Expected excluded or exterior landmark')


def _view(topo, cut, backend, successors):
    graph = topo.dfnd.dfn.region_graph
    rows = []
    for region in cut['regions']:
        hit = _sample(topo, region['witness_nm'], backend, region['hull'])
        access = 'open' if region['openings'] else 'enclosed'
        if hit['fit'] != 'free' or hit['access'] != access or not hit['feature_id']:
            raise ArithmeticError('Capacity witness lost its region or public parent')
        row = {k: hit[k] for k in ('component_id', 'feature_id', 'feature_type')}
        ids = []
        for patch in region['openings']:
            edge = _sample(topo, patch['witness_nm'], backend, 'boundary')
            if edge['access'] != 'open' or any(edge[k] != v for k, v in row.items()):
                raise ArithmeticError('Opening point belongs to another feature')
            (oid,) = [
                i
                for i, o in hit['openings'].items()
                if set(o['patch_ids']) & set(edge['patch_ids'])
            ]
            ids.append(oid)
        if sorted(ids) != sorted(hit['openings']):
            raise ArithmeticError('Missing or repeated physical opening')
        comp = graph['components'][hit['component_id'] - 1]
        support = sorted(
            {
                a
                for tid in comp['tetrahedron_ids']
                for a in graph['cells'][tid]['atom_indices']
            }
        )
        if support != sorted(topo[hit['feature_id']].atom_indices):
            raise ArithmeticError('Tetrahedral support changed in projection')
        rows.append(
            dict(
                **row,
                opening_ids=ids,
                mouth_ids=[hit['openings'][oid]['mouth_id'] for oid in ids],
                support=support,
            )
        )
    match(rows, graph['components'])
    for mark in cut['landmarks']:
        domain = 'outside' if mark['state'] == 'outside_domain' else 'interior'
        check_landmark(mark, _sample(topo, mark['position_nm'], backend, domain), rows)
    for child, index in zip(successors, cut.get('next_owners', []), strict=True):
        if type(index) is not int or not 0 <= index < len(rows):
            raise ValueError('Invalid previous-region index')
        hit = _sample(topo, child['witness_nm'], backend, child['hull'])
        check_landmark(dict(state='free', region=index), hit, rows)
    return rows


def _positions(topo, ref, backend):
    graph = topo.dfnd.dfn.region_graph
    rows = []
    for p in ref['positions']:
        hit = _sample(topo, p['position_nm'], backend, p['hull'])
        interior = p['free_in_space'] and p['hull'] != 'outside'
        if (
            (hit['fit'] == 'free') != p['free_in_space']
            or bool(hit['feature_id']) != interior
            or (hit['component_id'] is not None) != interior
            or (p['hull'] == 'outside' and hit['access'] != 'outside')
            or (p['hull'] != 'outside' and not interior and hit['access'] != 'excluded')
        ):
            raise ArithmeticError(f'Landmark differs at {p["position_nm"]}')
        if interior:
            cid = hit['component_id']
            owner = graph['components'][cid - 1]
            if (
                owner['id'] != cid
                or topo[hit['feature_id']].component_key != owner['component_key']
                or hit['access'] != ('open' if owner['opening_ids'] else 'enclosed')
            ):
                raise ArithmeticError('Inconsistent parent or exterior connection')
        rows.append(
            {
                k: hit[k]
                for k in ('fit', 'access', 'component_id', 'feature_id', 'feature_type')
            }
        )
    check_separation(ref['case'], rows)
    return rows


def _graphs(topo):
    graph = topo.dfnd.dfn.region_graph
    if topo.dfnd.dfn.query.dry_adjacency != 'face':
        raise ArithmeticError('Expected ordinary face adjacency')
    dry = [c.raw_record for c in topo.dfnd.dfn.components.dry]
    return dict(
        dry=dry_check(graph['cells'], dry),
        wet_key=_digest(
            'wet',
            {
                k: graph[k]
                for k in ('nodes', 'patches', 'seams', 'components', 'openings')
            },
        ),
    )


def _restored(topo):
    saved = _restore(topo)
    if (
        saved.to_records() != topo.to_records()
        or _digest('graph', saved.dfnd.dfn.region_graph)
        != _digest('graph', topo.dfnd.dfn.region_graph)
        or [c.raw_record for c in saved.dfnd.dfn.components.dry]
        != [c.raw_record for c in topo.dfnd.dfn.components.dry]
    ):
        raise ArithmeticError('Changed graph or public result after readback')
    return saved


def _local(topo, ref, backend):
    graph = topo.dfnd.dfn.region_graph
    if (
        _received_model(topo.dfnd, ref['pdb_sha256']).digest
        != ref['input_box_model_sha256']
    ):
        raise ArithmeticError('Changed input at receipt')
    families = _check_public(topo, graph)
    rows = _positions(topo, ref, backend)
    if _positions(_restored(topo), ref, backend) != rows:
        raise ArithmeticError('Changed landmark after readback')
    return dict(
        **_graphs(topo),
        positions=rows,
        public_families=dict(families),
        regions=len(graph['components']),
        openings=len(graph['openings']),
        region_witnesses=len(graph['nodes']),
        probe_A=ref['probe_A'],
    )


def _receive(topo, cut, model, hull, backend, successors):
    graph = topo.dfnd.dfn.region_graph
    profile = dict(
        input_box_model_sha256=model.digest,
        hull_planes=domain_planes(hull),
        regions=[
            dict(openings=[p['planes'] for p in r['openings']]) for r in cut['regions']
        ],
        public_families=dict(_check_public(topo, graph)),
    )
    result = inspect(topo, dict(pdb_sha256=model.source_sha256), profile)
    rows = _view(topo, cut, backend, successors)
    if _view(_restored(topo), cut, backend, successors) != rows:
        raise ArithmeticError('Changed witness after readback')
    # Recover each individual supporting plane, even if several openings
    # have identical counts or share a face.
    facets = hull.domain.to_record()['certificate']['facets']
    by_atoms = {tuple(f['source_ids']): k for k, f in enumerate(facets)}
    for region, row in zip(cut['regions'], rows, strict=True):
        if not region['openings'] and len(region['wall_sites']) == 4:
            check_cage(model, region['wall_sites'], region['witness_nm'])
        for patch, oid in zip(region['openings'], row['opening_ids'], strict=True):
            patches = graph['openings'][oid - 1]['patch_ids']
            actual = {
                by_atoms[tuple(graph['patches'][pid]['atom_indices'])]
                for pid in patches
            }
            if sorted(actual) != patch['planes']:
                raise ArithmeticError('Opening moved to different hull faces')
    return dict(**result, **_graphs(topo), parents=rows, probe_A=cut['probe_A'])


def replay(
    ref: dict,
    *,
    backend: Literal['rust', 'python', 'auto'] = 'auto',
    target: Path | None = None,
) -> list[dict]:
    """Replay the declared panel, optionally from an isolated wheel installation."""
    if not __debug__:
        raise RuntimeError('The catalogue checks require Python assertions')
    case = ref['case']
    catalog = CATALOG
    if target is not None:
        from topomt_dfnd_rust import _dfn_clip

        catalog = target.resolve() / 'topomt/data/synthetic'
        verify_files(
            target,
            Path(tpm.__file__),
            Path(_dfn_clip.__file__),
            catalog / f'{case}.pdb',
            ref['pdb_sha256'],
        )
    if ref['schema'] == LOCAL_SCHEMA:
        local = {key: value for key, value in ref.items() if key != 'observed'}
        if record_digest(local) != record_digest(local_reference(case, catalog)):
            raise ValueError('Expected a catalogue landmark reference')
        return [
            _local(run_pdb(catalog / f'{case}.pdb', 1.4, backend=backend), ref, backend)
        ]
    model = source(case, catalog)
    if (
        ref['pdb_sha256'] != model.source_sha256
        or ref['schema'] != SCHEMA
        or ref['hull_budget'] != HULL.to_record()
        or ref['power_budget'] != POWER.to_record()
        or tuple(c['probe_A'] for c in ref['cuts']) != PROBES[case]
        or ref['catalogue_positions'] != landmarks(case, model)
        or ref['septum'] != (septum(model) if case == 'two_chambers_septum' else None)
    ):
        raise ValueError('Different cases, source or proof budget')
    hull = domain(model)
    planes = domain_planes(hull)
    results = []
    for i, cut in enumerate(ref['cuts']):
        probe = cut['probe_A']
        nm = probe_nm(model, probe)
        current = replace(model, probe=nm)
        if (
            F(cut['probe_nm']) != nm
            or current.digest != cut['input_box_model_sha256']
            or replace(hull, probe=nm).digest != cut['hull_sha256']
            or cut['plane_count'] != len(planes)
            or cut['cells'] != len(model.atoms)
        ):
            raise ValueError('Different input, hull or source-cell count')
        topo = run_pdb(catalog / f'{case}.pdb', probe, backend=backend)
        successors = ref['cuts'][i + 1]['regions'] if i + 1 < len(ref['cuts']) else []
        results.append(_receive(topo, cut, current, hull, backend, successors))
    return results


def read(case: str) -> dict:
    """Load a versioned receipt by its fixed catalogue name."""
    if case not in PROBES:
        raise ValueError('Unknown layer case')
    ref = json.loads((STUDIES / case / 'reference_v1.json').read_text())
    if (
        ref['case'] != case
        or ref['schema'] != SCHEMA
        or ref['pdb_sha256'] != source(case).source_sha256
    ):
        raise ValueError('Changed layer receipt or source')
    return ref


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=PROBES)
    parser.add_argument('--reference', type=Path)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--installed', type=Path)
    parser.add_argument('--backend', choices=('rust', 'python', 'auto'), default='auto')
    args = parser.parse_args()
    if bool(args.reference) != bool(args.output):
        parser.error('Provide both reference and output or neither')
    row = json.loads(args.reference.read_text()) if args.reference else read(args.case)
    if row['case'] != args.case:
        raise ValueError('Different layer case')
    actual = replay(row, backend=args.backend, target=args.installed)
    if args.output:
        row['observed'] = actual
        args.output.write_text(json.dumps(row, sort_keys=True, indent=2) + '\n')
    elif row['observed'] != actual:
        raise ArithmeticError('Archived observation changed')
    print(args.case, record_digest(row))
    for sample in actual:
        print(
            sample['probe_A'],
            sample['public_families'],
            sample['region_witnesses'],
            sample['dry']['cells'],
            sample['dry']['edges'],
        )
