"""Replay the developer-only dry-cell experiment on a pinned protein frame."""

import argparse
import json
from collections import Counter
from collections.abc import Iterator
from contextlib import contextmanager, nullcontext
from functools import cache
from pathlib import Path
from unittest.mock import patch

import topomt as tpm
from devtools.benchlab.protein_shared_faces import (
    CASES,
    ROOT,
    _check_record,
    _digest,
    run,
)
from topomt.dfnd.core.probe_regions import ProbeAtlas, dot, sub


@contextmanager
def dry_prefilter() -> Iterator[None]:
    """Try exact whole-cell coverage after face-plane construction for one frame."""
    classify = ProbeAtlas.regions

    @cache
    def squared_edge(atlas, i, j):
        delta = sub(atlas.xyz[i], atlas.xyz[j])
        return dot(delta, delta)

    def regions(atlas, ids, planes):
        a, b, c, d = ids
        ab, ac, ad = (
            squared_edge(atlas, a, b),
            squared_edge(atlas, a, c),
            squared_edge(atlas, a, d),
        )
        bc, bd, cd = (
            squared_edge(atlas, b, c),
            squared_edge(atlas, b, d),
            squared_edge(atlas, c, d),
        )
        wa, wb, wc, wd = (atlas.weights[i] for i in ids)
        if (
            3 * max(ab, ac, ad, bc, bd, cd) <= 8 * min(wa, wb, wc, wd)
            or max(ab, ac, ad) <= wa
            or max(ab, bc, bd) <= wb
            or max(ac, bc, cd) <= wc
            or max(ad, bd, cd) <= wd
        ):
            return 'dry_prefilter', []
        return classify(atlas, ids, planes)

    with patch.object(ProbeAtlas, 'regions', regions):
        yield


def geometry_record(topography: tpm.Topography) -> dict:
    """Check all dry cells and blocked shared faces and fingerprint both graph views."""
    data = getattr(topography, 'dfnd', None)
    if (
        data is None
        or data.dfn.region_graph is None
        or data.dfn.query.dry_adjacency != 'face'
    ):
        raise ValueError('The study requires strict DFND with face-adjacent dry banks')
    graph = data.dfn.region_graph
    cells = graph['cells']
    dry_ids = {
        c['tetrahedron_id']
        for c in cells
        if c['rule'] != 'flat' and not c['region_ids']
    }
    banks = [bank.raw_record for bank in data.dfn.components.dry]
    if Counter(i for b in banks for i in b['tetrahedron_indices']) != Counter(dry_ids):
        raise ValueError(
            'Each full-dimensional dry tetrahedron must belong to one bank'
        )
    rows = [
        (i, data.mesh.neighbors(i, include_ocean=True), cells[i]['atom_indices'])
        for i in sorted(dry_ids)
    ]
    expected_edges = {
        (i, j) for i, neighbors, _ in rows for j in neighbors if i < j and j in dry_ids
    }
    edges = {
        (e['source_tetrahedron_id'], e['target_tetrahedron_id'])
        for b in banks
        for e in b['dry_edges']
    }
    if edges != expected_edges:
        raise ValueError(
            'Dry edges must recover the blocked shared faces in this face-adjacent study'
        )
    for bank in banks:
        support = sorted(
            tuple(cells[i]['atom_indices']) for i in bank['tetrahedron_indices']
        )
        if support != sorted(map(tuple, bank['tetrahedron_support'])):
            raise ValueError('A dry bank lost its source-atom support')
    dry = dict(
        components=banks,
        core=next(iter(banks), None),
        islands=banks[1:],
        interfaces=data.raw['dry_interfaces'],
        motifs=data.raw['dry_motifs'],
    )
    # Preserve flat rows and structural counters while ignoring the choice of
    # certificate and the number of local calculations each implementation made.
    geometry = dict(
        graph,
        cells=[dict(c, rule='flat' if c['rule'] == 'flat' else 'solid') for c in cells],
        work={
            key: value
            for key, value in graph['work'].items()
            if key not in ('cells_by_rule', 'faces_evaluated', 'edges_evaluated')
        },
    )
    return dict(
        scientific_graph_sha256=_digest(geometry),
        dry_sha256=_digest(
            dict(banks_and_interfaces_and_motifs=dry, adjacency_and_source_atoms=rows)
        ),
        dry_counts=dict(
            cells=len(dry_ids),
            edges=len(edges),
            banks=len(banks),
            interfaces=len(dry['interfaces']),
            motifs=len(dry['motifs']),
        ),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--system', choices=CASES, required=True)
    parser.add_argument('--rust-library', type=Path)
    parser.add_argument('--with-filter', action='store_true')
    args = parser.parse_args()
    with dry_prefilter() if args.with_filter else nullcontext():
        row = run(args.system, args.rust_library, inspect_topography=geometry_record)
    if not args.with_filter:
        _check_record(row)
    receipt = ROOT / 'devguide/DFND/corrections/protein_dry_prefilter_2026_12_02.json'
    system_record = json.loads(receipt.read_text())['systems'][args.system]
    expected_hits = system_record['certified_cells'] if args.with_filter else 0
    if row['cells_by_rule'].get('dry_prefilter', 0) != expected_hits:
        raise ValueError(f'{args.system} differs in the number of certified dry cells')
    for key, expected in system_record['expected'].items():
        if row[key] != expected:
            raise ValueError(f'{args.system} differs in {key}')
    print(json.dumps(row, sort_keys=True))
