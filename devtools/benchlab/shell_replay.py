"""Compare strict DFND, public point queries and trusted readback to shell cuts."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path
from typing import Literal

import topomt as tpm
from devtools.benchlab.catalog_topology import _check_public, inspect, run_pdb
from devtools.benchlab.depression_install import verify_files
from devtools.benchlab.depression_replay import dry_check
from devtools.benchlab.shell_panel import PROBES, SCHEMA, hull, source
from devtools.benchlab.shell_reference import probe_nm
from devtools.benchlab.static_morphology_closeout import _atom_roles
from devtools.benchlab.synthetic_inventory import CATALOG, STUDIES
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import record_digest
from devtools.reference_validator.power_contracts import domain_planes
from topomt import pyunitwizard as puw
from topomt.dfnd.identity import _digest


def inheritance(
    previous: dict, current: dict, old: list[int], new: list[int]
) -> list[list[int]]:
    """Relate query-local opening IDs through nested reference patches."""
    for cut, ids in ((previous, old), (current, new)):
        if len(set(ids)) != len(ids) or len(ids) != len(cut['openings']):
            raise ValueError('Witness assignment must be a bijection')
    pairs = []
    for i, j in enumerate(current['previous_opening_indices']):
        if not 0 <= j < len(old) or not set(current['openings'][i]['planes']) <= set(
            previous['openings'][j]['planes']
        ):
            raise ValueError('Invalid aperture predecessor')
        pairs.append([new[i], old[j]])
    if len(pairs) != len(new):
        raise ValueError('Missing predecessor')
    return pairs


def _sample(topo, xyz, backend, domain):
    profile = topo.get_probe_access_profile(
        puw.quantity(list(map(F, xyz)), 'nm'), backend=backend
    )
    (sample,) = profile['samples']
    if (
        profile['hull'] != domain
        or not sample['from_capture']
        or list(map(F, profile['position_nm'])) != list(map(F, xyz))
    ):
        raise ArithmeticError('Point changed position or hull membership')
    return sample


def _opening(topo, patch, backend):
    sample = _sample(topo, patch['witness_nm'], backend, 'boundary')
    if sample['fit'] != 'free' or sample['access'] != 'open':
        raise ArithmeticError('A verified hull point does not reach the exterior')
    (oid,) = [
        i
        for i, o in sample['openings'].items()
        if set(o['patch_ids']) & set(sample['patch_ids'])
    ]
    return oid


def _view(topo, cut, backend):
    center = _sample(topo, [0, 0, 0], backend, 'interior')
    expected = (
        ('open' if cut['openings'] else 'enclosed')
        if cut['origin_free']
        else 'excluded'
    )
    if (
        (center['fit'] == 'free') != cut['origin_free']
        or center['access'] != expected
        or len(center['openings'] or {}) != len(cut['openings'])
    ):
        raise ArithmeticError('Origin occupancy, connectivity or openings changed')
    ids = [_opening(topo, p, backend) for p in cut['openings']]
    if sorted(ids) != sorted(center['openings'] or {}):
        raise ArithmeticError('Aperture witnesses do not cover all DFND openings')
    return dict(
        center={k: center[k] for k in ('fit', 'access', 'feature_id', 'feature_type')},
        opening_ids=ids,
        mouth_ids=[center['openings'][i]['mouth_id'] for i in ids],
    )


def _inspect(topo, cut, model, planes):
    graph = topo.dfnd.dfn.region_graph
    profile = dict(
        input_box_model_sha256=model.digest,
        hull_planes=planes,
        regions=[dict(openings=[p['planes'] for p in cut['openings']])]
        if cut['regions']
        else [],
        public_families=dict(_check_public(topo, graph)),
    )
    result = inspect(topo, dict(pdb_sha256=model.source_sha256), profile)
    if topo.dfnd.dfn.query.dry_adjacency != 'face':
        raise ArithmeticError('Expected ordinary face adjacency')
    result['dry'] = dry_check(
        graph['cells'], [c.raw_record for c in topo.dfnd.dfn.components.dry]
    )
    result['wet_key'] = _digest(
        'wet',
        {k: graph[k] for k in ('nodes', 'patches', 'seams', 'components', 'openings')},
    )
    return result


def _receive(topo, cut, model, planes, backend, contacts):
    result = _inspect(topo, cut, model, planes)
    view = _view(topo, cut, backend)
    fid = view['center']['feature_id']
    if bool(fid) != bool(cut['regions']):
        raise ArithmeticError('Shell needs a separate anchor outside the origin')
    saved = _restore(topo)
    if (
        saved.to_records() != topo.to_records()
        or _view(saved, cut, backend) != view
        or _digest('graph', saved.dfnd.dfn.region_graph)
        != _digest('graph', topo.dfnd.dfn.region_graph)
        or [c.raw_record for c in saved.dfnd.dfn.components.dry]
        != [c.raw_record for c in topo.dfnd.dfn.components.dry]
    ):
        raise ArithmeticError('Public graph or anchor readback changed')
    if fid:
        graph = topo.dfnd.dfn.region_graph
        support = sorted(
            {i for c in graph['cells'] if c['region_ids'] for i in c['atom_indices']}
        )
        if support != sorted(
            topo[fid].atom_indices
        ) or saved.get_feature_spatial_support(fid) != topo.get_feature_spatial_support(
            fid
        ):
            raise ArithmeticError('Wet support or readback changed')
        result['support'] = support
        if contacts:
            roles = _atom_roles(saved, fid)
            if (
                roles['support_atom_indices'] != support
                or roles['wall_atom_indices'] != cut['wall_sites']
                or roles['contactable_atom_indices'] != cut['wall_sites']
            ):
                raise ArithmeticError(
                    'Power-cell owners disagree with the physical wall or contacts'
                )
    return dict(**result, **view)


def replay(
    ref: dict,
    *,
    backend: Literal['rust', 'python', 'auto'] = 'auto',
    target: Path | None = None,
    contacts: bool = False,
) -> list[dict]:
    """Check a frozen reference in source or against an installed wheel."""
    if not __debug__:
        raise RuntimeError('The catalogue checks require Python assertions')
    case = ref['case']
    if contacts and sum(c['probe_A'] == PROBES[case][-1] for c in ref['cuts']) != 1:
        raise ValueError('Detailed contacts require exactly one catalogue cut')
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
    model = source(case, catalog)
    domain = hull(model)
    if (
        ref['schema'] != SCHEMA
        or ref['zero_probe_box_sha256'] != model.digest
        or ref['pdb_sha256'] != model.source_sha256
        or ref['zero_probe_hull_sha256'] != domain.digest
    ):
        raise ValueError('Different shell source or numerical model')
    results: list[dict] = []
    previous = None
    for i, cut in enumerate(ref['cuts']):
        probe = cut['probe_A']
        nm = probe_nm(model, probe)
        if F(cut['probe_nm']) != nm:
            raise ValueError('Different probe conversion')
        topo = run_pdb(catalog / f'{case}.pdb', probe, backend=backend)
        result = _receive(
            topo,
            cut,
            replace(model, probe=nm),
            domain_planes(domain),
            backend,
            contacts and probe == PROBES[case][-1],
        )
        if previous is not None:
            links = inheritance(
                ref['cuts'][i - 1],
                cut,
                results[-1]['opening_ids'],
                result['opening_ids'],
            )
            for patch, (_, oid) in zip(cut['openings'], links, strict=True):
                if _opening(previous, patch, backend) != oid:
                    raise ArithmeticError('Opening witness changed its predecessor')
            result['to_previous'] = links
        results.append(dict(probe_A=probe, **result))
        previous = topo
    return results


def read(case: str) -> dict:
    """Check reference and observed results against the stored case identity."""
    row = json.loads((STUDIES / case / 'reference_v1.json').read_text())
    model = source(case)
    if (
        row['case'] != case
        or row['schema'] != SCHEMA
        or row['zero_probe_box_sha256'] != model.digest
        or row['pdb_sha256'] != model.source_sha256
    ):
        raise ValueError('Source changed')
    return row


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=PROBES)
    parser.add_argument('--reference', type=Path)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--installed', type=Path)
    parser.add_argument(
        '--contacts',
        action='store_true',
        help='Check detailed atom contacts at the catalogue probe after readback',
    )
    parser.add_argument('--backend', choices=('rust', 'python', 'auto'), default='auto')
    args = parser.parse_args()
    if bool(args.reference) != bool(args.output):
        parser.error('Provide both reference and output or neither')
    row = json.loads(args.reference.read_text()) if args.reference else read(args.case)
    if row['case'] != args.case:
        raise ValueError('Unexpected shell case')
    results = replay(
        row, backend=args.backend, target=args.installed, contacts=args.contacts
    )
    if args.output:
        row['observed'] = results
        args.output.write_text(json.dumps(row, sort_keys=True, indent=2) + '\n')
    elif row['observed'] != results:
        raise ArithmeticError('Archived public panel changed')
    print(args.case, record_digest(row))
    for r in results:
        print(
            r['probe_A'],
            r['public_families'],
            r['region_witnesses'],
            r['dry']['cells'],
            r['dry']['edges'],
        )
