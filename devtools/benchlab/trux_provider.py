"""Time the public DFND mesh, strict query and projection on archived 2PK4."""

import argparse
import gc
import json
import os
import platform
import resource
from collections import Counter
from hashlib import file_digest, sha256
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter
from zipfile import ZipFile

import numpy as np
import scipy

from devtools.benchlab.trux_receiving import ROOT, normalized, provenance
from devtools.reference_validator.model import record_digest
from topomt import pyunitwizard as puw
from topomt.dfnd import DelaunayFlowNetwork, DFNDMeshConfig, DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core import _native_clipping

SOURCE = ROOT / 'topomt/data/CASTp_3.0_server/2pk4.zip'
PDB_SHA = '491d6fc18883b7b3f82c8b9c85023129a7390c7120ba94eb16b199801f2ee1c1'
QUERY = DFNDQuery(probe_radius=0.14, connectivity_policy='shared_faces')
PROVIDERS = ('scipy', 'trux')
TIMES = ('preparation_s', 'strict_s', 'public_s', 'total_s')
SOURCE_FILES = (
    'devtools/benchlab/trux_provider.py',
    'topomt/dfnd/_trux.py',
    'topomt/dfnd/config.py',
    'topomt/dfnd/graph.py',
    'topomt/dfnd/api.py',
    'topomt/delaunay_mesh.py',
)


def _measurement(value, unit):
    return (
        None if value is None else round(float(puw.get_value(value, to_unit=unit)), 12)
    )


def _signature(network, raw, topo):
    graph = raw['raw']['region_graph']
    cells, neighbors = normalized(
        network.mesh.oriented_simplices, network.simplex_neighbors
    )
    support = {
        i: tuple(map(int, atoms))
        for i, atoms in enumerate(network.atom_indices_map[network.tetra_atoms])
    }
    nodes = {r['id']: r['support_key'] for r in graph['nodes']}
    components = {
        r['id']: tuple(sorted(nodes[i] for i in r['region_ids']))
        for r in graph['components']
    }
    patches = {
        p['id']: (
            tuple(p['atom_indices']),
            p['on_hull'],
            tuple(sorted(nodes[i] for i in p['region_ids'])),
        )
        for p in graph['patches']
    }
    mouths = {
        p['id']: (
            components[p['component_id']],
            tuple(sorted(patches[i] for i in p['patch_ids'])),
        )
        for p in graph['openings']
    }
    dry = raw['dry']['components']
    dry_edges = sorted(
        tuple(
            sorted(
                (
                    support[e['source_tetrahedron_id']],
                    support[e['target_tetrahedron_id']],
                )
            )
        )
        for c in dry
        for e in c['dry_edges']
    )
    gates = {
        tuple(sorted(int(network.atom_indices_map[i]) for i in k)): v
        for k, v in network.unique_face_r_gates_map.items()
    }
    gate_atoms = sorted(gates)
    public = []
    descriptors = []
    for feature in topo.values():
        atoms = tuple(sorted(map(int, feature.atom_indices)))
        if feature.feature_type == 'mouth':
            key = (
                'mouth',
                atoms,
                tuple(sorted(tuple(sorted(f)) for f in feature.faces)),
            )
            measurements = (
                _measurement(feature.area, 'nm**2'),
                _measurement(feature.R_gate_min, 'nm'),
            )
        else:
            key = (
                feature.feature_type,
                atoms,
                tuple(
                    sorted(
                        tuple(sorted(map(int, f.atom_indices)))
                        for f in topo.children_of(feature.feature_id)
                    )
                ),
            )
            measurements = (
                _measurement(
                    getattr(feature, 'volume_solvent_accessible', None), 'nm**3'
                ),
            )
        public.append(key)
        descriptors.append((key, measurements))

    edge_rows = []
    for edge in raw['raw']['edges']:
        atoms = tuple(sorted(edge['atom_indices']))
        tets = sorted(support[i] for i in edge['tetrahedron_ids'])
        if not tets or any(not set(atoms).issubset(tet) for tet in tets):
            raise ArithmeticError('A DFND edge is misaligned with its cells')
        edge_rows.append((atoms, edge['length'], tets))

    return dict(
        prepared=sha256(
            b''.join(
                a.astype(dtype).tobytes()
                for a, dtype in (
                    (network.atom_coords, '<f8'),
                    (network.atom_radii, '<f8'),
                    (network.atom_indices_map, '<i8'),
                )
            )
        ).hexdigest(),
        mesh=sha256(
            cells.astype('<i8').tobytes() + neighbors.astype('<i8').tobytes()
        ).hexdigest(),
        face_gates=record_digest([(k, gates[k]) for k in gate_atoms]),
        mesh_edges=record_digest(sorted(edge_rows)),
        wet_cells=record_digest(
            sorted(
                (
                    tuple(r['atom_indices']),
                    r['rule'],
                    tuple(sorted(nodes[i] for i in r['region_ids'])),
                )
                for r in graph['cells']
            )
        ),
        wet_components=record_digest(sorted(components.values())),
        wet_patches=record_digest(sorted(patches.values())),
        wet_seams=record_digest(
            sorted(
                tuple(sorted(patches[i] for i in seam['patch_ids']))
                for seam in graph['seams']
            )
        ),
        openings=record_digest(sorted(mouths.values())),
        dry_components=record_digest(
            sorted(sorted(support[i] for i in r['tetrahedron_indices']) for r in dry)
        ),
        dry_edges=record_digest(dry_edges),
        public_features=record_digest(sorted(public)),
        public_descriptors=record_digest(sorted(descriptors, key=repr)),
        inventory=dict(
            sites=len(network.atom_coords),
            cells=len(cells),
            wet_nodes=len(nodes),
            wet_components=len(components),
            openings=len(mouths),
            dry_cells=sum(len(c['tetrahedron_indices']) for c in dry),
            dry_components=len(dry),
            dry_edges=len(dry_edges),
            features=dict(Counter(f.feature_type for f in topo.values())),
        ),
    )


def _run(path, provider):
    gc.collect()
    config = DFNDMeshConfig(triangulation_provider=provider)
    start = perf_counter()
    network = DelaunayFlowNetwork(str(path), **config.to_dict())
    prepared = perf_counter()
    raw = network.get_topography(query=QUERY, backend='rust', workers=1)
    queried = perf_counter()
    topo = _topography_from_dfnd_result(str(path), network, raw)
    end = perf_counter()
    times = dict(
        zip(
            TIMES,
            (prepared - start, queried - prepared, end - queried, end - start),
            strict=True,
        )
    )
    return times, _signature(network, raw, topo)


def replay(repetitions: int) -> dict:
    """Replay one real frame with the ordinary public DFND preparation on each arm."""
    import trux as trx

    with ZipFile(SOURCE) as archive:
        pdb = archive.read('2pk4.pdb')
    if sha256(pdb).hexdigest() != PDB_SHA:
        raise ValueError('The archived 2PK4 input has changed')
    clipper = _native_clipping._load_installed_extension()
    if clipper is None:
        raise RuntimeError('This replay needs the Rust clipping companion')
    with open(clipper.__file__, 'rb') as binary:
        clipping_sha = file_digest(binary, 'sha256').hexdigest()

    timings: dict[str, list[dict[str, float]]] = {p: [] for p in PROVIDERS}
    signatures: dict[str, list[dict]] = {p: [] for p in PROVIDERS}
    with TemporaryDirectory(prefix='topomt-trux-2pk4-') as directory:
        path = Path(directory) / '2pk4.pdb'
        path.write_bytes(pdb)
        for repeat in range(repetitions):
            order = PROVIDERS if repeat % 2 == 0 else reversed(PROVIDERS)
            for provider in order:
                run, signature = _run(path, provider)
                timings[provider].append(run)
                signatures[provider].append(signature)
                print(
                    provider, repeat + 1, *(round(run[k], 4) for k in TIMES), flush=True
                )
    baseline = signatures['scipy'][0]
    comparisons = {
        key: all(s[key] == value for rows in signatures.values() for s in rows)
        for key, value in baseline.items()
    }
    return dict(
        schema='topomt.benchlab.trux-provider/1',
        case='2PK4',
        frame=0,
        pdb_sha256=PDB_SHA,
        source_archive_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        trux=provenance(trx),
        scipy=scipy.__version__,
        numpy=np.__version__,
        python=platform.python_version(),
        clipping_sha256=clipping_sha,
        topomt_source_sha256={
            name: sha256((ROOT / name).read_bytes()).hexdigest()
            for name in SOURCE_FILES
        },
        query=QUERY.to_dict(),
        cpu_affinity=sorted(os.sched_getaffinity(0)),
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        timings_s=timings,
        signatures=signatures,
        agreement=comparisons,
        medians_s={
            p: {key: median(r[key] for r in rows) for key in TIMES}
            for p, rows in timings.items()
        },
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--repetitions', type=int, default=3)
    args = parser.parse_args()
    if args.repetitions < 1 or args.output.exists():
        parser.error('Use at least one pair and a fresh output path')
    result = replay(args.repetitions)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    if not all(result['agreement'].values()):
        raise SystemExit(f'Disagreements recorded in {args.output}')
