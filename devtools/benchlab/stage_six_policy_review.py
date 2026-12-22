"""Compare explicit DFND policies on the Stage 6 synthetic controls."""

import argparse
import json
import platform
from collections import Counter
from hashlib import sha256
from pathlib import Path
from time import perf_counter

import scipy

from devtools.benchlab.passage_banks import _geometry
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result

ROOT = Path(__file__).resolve().parents[2] / 'topomt/data'
INPUTS = (
    ROOT / 'systems/synthetic/separated_gates.pdb',
    ROOT / 'synthetic/thin_tube_r35.pdb',
    ROOT / 'synthetic/surface_groove.pdb',
    ROOT / 'synthetic/pathological_jittered_cube.pdb',
)
POLICIES = (
    ('local_capacity', 'face'),
    ('shared_faces', 'face'),
    ('shared_faces', 'positive_area'),
    ('shared_faces', 'edge'),
    ('shared_faces', 'vertex'),
)


def _case(path):
    start = perf_counter()
    network = DelaunayFlowNetwork(str(path))
    mesh_s = perf_counter() - start
    strict_support = []
    policies = {}
    for wet, dry in POLICIES:
        query = DFNDQuery(probe_radius=0.14, connectivity_policy=wet, dry_adjacency=dry)
        start = perf_counter()
        result = network.get_topography(
            query=query, backend='python', workers=1, min_size=0
        )
        found = perf_counter()
        topo = _topography_from_dfnd_result(None, network, result)
        registered = perf_counter()
        banks = result['dry']['components']
        dry_ids = sorted(t for bank in banks for t in bank['tetrahedron_indices'])
        graph = topo.dfnd.dfn.region_graph
        families = dict(Counter(f.feature_type for f in topo.values()))
        strict = wet == 'shared_faces'
        if strict:
            strict_support.append((_geometry(graph), dry_ids, families))
        policies[f'{wet}/{dry}'] = dict(
            detection_s=round(found - start, 6),
            registration_s=round(registered - found, 6),
            result_key=topo.dfnd.dfn.parameters['result_key'],
            dry_banks=len(banks),
            dry_cells=len(dry_ids),
            physical_openings=len(graph['openings']) if strict else None,
            feature_types=families,
        )
    if any(item != strict_support[0] for item in strict_support[1:]):
        raise ValueError(
            f'Dry policy changed the wet graph, dry cells or families for {path}'
        )
    return dict(
        input_sha256=sha256(path.read_bytes()).hexdigest(),
        substrate_key=network.substrate_key,
        mesh_s=round(mesh_s, 6),
        policies=policies,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    evidence = dict(
        schema='topomt.benchlab.stage-six-policy-review/1',
        host=platform.node(),
        python=platform.python_version(),
        scipy=scipy.__version__,
        probe_nm=0.14,
        strict_backend='python',
        workers=1,
        records={path.stem: _case(path) for path in INPUTS},
    )
    args.output.write_text(json.dumps(evidence, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
