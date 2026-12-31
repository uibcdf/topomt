"""Bind the independent depression controls to strict DFND and public readback."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

import topomt as tpm
from devtools.benchlab.catalog_topology import _check_public, _received_model
from devtools.benchlab.depression_maxima import maxima
from devtools.benchlab.depression_sections import CASES, compare, measure, source_models
from devtools.benchlab.static_morphology_closeout import _atom_roles
from devtools.benchlab.synthetic_inventory import CATALOG, STUDIES
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import record_digest
from topomt import pyunitwizard as puw
from topomt.dfnd.identity import _digest

SCHEMA = 'topomt.benchlab.depression-sections/1'


def dry_check(cells: list, rows: list, policy: str = 'face') -> dict:
    """Rebuild dry ownership and ordinary face incidence from source atoms."""
    dry = {
        c['tetrahedron_id']: tuple(sorted(c['atom_indices']))
        for c in cells
        if c['rule'] != 'flat' and not c['region_ids']
    }
    if Counter(i for row in rows for i in row['tetrahedron_indices']) != Counter(
        dry.keys()
    ):
        raise ArithmeticError(
            'Dry ownership differs from the full-dimensional complement'
        )
    faces = defaultdict(list)
    for i, atoms in dry.items():
        for f in combinations(atoms, 3):
            faces[f].append(i)
    expected = {tuple(sorted(ids)) for ids in faces.values() if len(ids) == 2}
    pairs = []
    for row in rows:
        ids = set(row['tetrahedron_indices'])
        if sorted(dry[i] for i in ids) != sorted(
            tuple(t) for t in row['tetrahedron_support']
        ):
            raise ArithmeticError('Source atoms changed within a dry component')
        neighbors = defaultdict(set)
        for edge in row['dry_edges']:
            i, j = edge['source_tetrahedron_id'], edge['target_tetrahedron_id']
            if i == j or i not in ids or j not in ids:
                raise ArithmeticError('Dry edge lacks two distinct owned cells')
            neighbors[i].add(j)
            neighbors[j].add(i)
            pairs.append((min(i, j), max(i, j)))
        if not ids:
            raise ArithmeticError('Empty dry component')
        seen = set()
        stack = [min(ids)]
        while stack:
            i = stack.pop()
            if i not in seen:
                seen.add(i)
                stack.extend(neighbors[i] - seen)
        if seen != ids:
            raise ArithmeticError('Disconnected dry face graph')
    actual = set(pairs)
    if (
        not expected <= actual
        or (policy == 'face' and actual != expected)
        or len(actual) != len(pairs)
    ):
        raise ArithmeticError('Dry face incidence changed')
    return dict(
        policy=policy,
        cells=len(dry),
        components=len(rows),
        edges=len(actual),
        additional_pairs=len(actual - expected),
        support_key=_digest('cells', sorted(dry.items())),
        graph_key=_digest('dry', rows),
    )


def _path(topo, section):
    stations = [section['roof_nm']] + [s['point_nm'] for s in section['slices']]
    observations = []
    for idx, p in enumerate(stations):
        profile = topo.get_probe_access_profile(puw.quantity(list(map(F, p)), 'nm'))
        (sample,) = profile['samples']
        if (
            profile['position_nm'] != p
            or profile['hull'] != ('boundary' if not idx else 'interior')
            or sample['fit'] != 'free'
            or sample['access'] != 'open'
            or not sample['feature_id']
            or not sample['from_capture']
        ):
            raise ArithmeticError(f'Unexpected point along a certified path at {p}')
        if not idx:
            (oid,) = [
                k
                for k, v in sample['openings'].items()
                if set(v['patch_ids']) & set(sample['patch_ids'])
            ]
            path = {
                k: sample[k] for k in ('component_id', 'feature_id', 'feature_type')
            }
            path.update(opening=oid, mouth=sample['openings'][oid]['mouth_id'])
        if sample['feature_id'] != path['feature_id'] or oid not in sample['openings']:
            raise ArithmeticError('A free column changed its parent or roof opening')
        observations.append(sample['region_ids'])
    return dict(**path, regions=observations)


def _query(case, backend, policy, *, catalog=CATALOG):
    return tpm.get_topography(
        str(catalog / f'{case}.pdb'),
        method='dfnd',
        probe_radius=puw.quantity(1.4, 'angstroms'),
        connectivity_policy='shared_faces',
        dry_adjacency=policy,
        min_size=0,
        workers=1,
        backend=backend,
    )


def _topology(topo, model, section, policy):
    data = topo.dfnd
    if _received_model(data, model.source_sha256) != model:
        raise ArithmeticError('DFND received different sites, radii, order or probe')
    graph = data.dfn.region_graph
    families = dict(_check_public(topo, graph))
    dry = dry_check(
        graph['cells'], [c.raw_record for c in data.dfn.components.dry], policy
    )
    path = _path(topo, section)
    return dict(
        path=path,
        families=families,
        local_regions=len(graph['nodes']),
        openings=len(graph['openings']),
        dry=dry,
        wet_key=_digest(
            'wet',
            {
                k: graph[k]
                for k in ('nodes', 'patches', 'seams', 'components', 'openings')
            },
        ),
    )


def _capture(case, model, section, backend, policy):
    topo = _query(case, backend, policy)
    result = _topology(topo, model, section, policy)
    path = result['path']
    fid = path['feature_id']
    roles = _atom_roles(topo, fid)
    ends = [section['entry']]
    for row in section['slices']:
        for axis in 'xy':
            ends.extend(row[axis]['ends'])
    for reversal in section['reversals'].values():
        ends.extend(reversal['span']['ends'])
    hits = sorted({i for event in ends for i in event['atoms']})
    if not set(hits) <= set(roles['contactable_atom_indices']):
        raise ArithmeticError('An all-atom first contact is missing from its parent')
    restored = _restore(topo)
    if (
        restored.to_records() != topo.to_records()
        or restored.get_feature_spatial_support(fid)
        != topo.get_feature_spatial_support(fid)
        or _path(restored, section) != path
        or _atom_roles(restored, fid) != roles
    ):
        raise ArithmeticError('A trusted readback changed the public evidence')
    return dict(**result, roles=roles, first_contacts=hits)


def study(case: str, *, backend: str = 'auto', policy: str = 'face') -> dict:
    """Compare the two independent models before receiving the public result."""
    decimal, received = source_models(case)
    a, b = measure(decimal), measure(received)
    compare(a, b)
    if not a['slices']:
        raise ValueError('A blocked roof requires a separate route study')
    a['escape'], b['escape'] = maxima(decimal), maxima(received)
    if a['escape']['status'] != b['escape']['status']:
        raise ArithmeticError('Escape conclusion changes between numerical models')
    result = _capture(case, received, b, backend, policy)
    return dict(
        schema=SCHEMA,
        case=case,
        pdb_sha256=decimal.source_sha256,
        decimal=a,
        received=b,
        result=result,
    )


def read(case: str) -> dict:
    """Read the case-specific receipt and reject changed source bytes."""
    name = 'sections_v1.json' if case == 'surface_groove' else 'reference_v1.json'
    row = json.loads((STUDIES / case / name).read_text())
    decimal, received = source_models(case)
    if (
        row['schema'] != SCHEMA
        or row['case'] != case
        or row['pdb_sha256'] != decimal.source_sha256
        or row['decimal']['box_model_sha256'] != decimal.digest
        or row['received']['box_model_sha256'] != received.digest
    ):
        raise ValueError('The ordered input model changed')
    compare(row['decimal'], row['received'])
    return row


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('auto', 'rust', 'python'), default='auto')
    parser.add_argument('--dry', choices=('face', 'positive_area'), default='face')
    args = parser.parse_args()
    row = study(args.case, backend=args.backend, policy=args.dry)
    args.output.write_text(json.dumps(row, sort_keys=True, indent=2) + '\n')
    print(record_digest(row))
