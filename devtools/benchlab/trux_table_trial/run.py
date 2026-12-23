"""Compare rebuilding topology against a checked T-Rux table handoff."""

import argparse
import gc
import json
import resource
from collections import Counter
from fractions import Fraction
from hashlib import file_digest, sha256
from statistics import median
from time import perf_counter

import numpy as np
import trux as trx

from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core import _native_clipping

from .trux_receiving import CASES, build_substrate, check_tables, normalized, prepare

TABLE_FIELDS = (
    'face_atom_keys_per_tet_face',
    'face_r_gates_per_tet_face',
    'face_ids_per_tet_face',
    'edge_ids_per_tet_edge',
    'unique_edge_atoms_local',
    'sources',
    'targets',
    'edge_weights',
    'edge_source_faces',
    'edge_target_faces',
    'face_intrusion_suspect_per_tet_face',
)


def encode_numpy_and_rationals(value):
    if isinstance(value, np.ndarray) and not value.dtype.hasobject:
        dense = np.ascontiguousarray(value)
        return {
            'dtype': value.dtype.str,
            'shape': value.shape,
            'sha256': sha256(dense.view(np.uint8)).hexdigest(),
        }
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, Fraction):
        return {'fraction': [str(value.numerator), str(value.denominator)]}
    raise TypeError(f'Cannot fingerprint a {type(value).__name__}')


ENCODER = json.JSONEncoder(
    sort_keys=True, separators=(',', ':'), default=encode_numpy_and_rationals
)


def record_fingerprint(record):
    """Hash ordered record lists in bounded chunks, outside the clock."""
    out = sha256()

    def visit(value):
        if isinstance(value, dict):
            out.update(b'{')
            for key, item in sorted(value.items()):
                out.update(ENCODER.encode(key).encode('ascii'))
                out.update(b':')
                visit(item)
                out.update(b',')
            out.update(b'}')
        elif isinstance(value, (list, tuple)):
            out.update(b'[')
            for start in range(0, len(value), 256):
                out.update(ENCODER.encode(value[start : start + 256]).encode('ascii'))
            out.update(b']')
        else:
            out.update(ENCODER.encode(value).encode('ascii'))

    visit(record)
    return out.hexdigest()


def topology_fingerprint(network):
    checksums = {}
    for name in TABLE_FIELDS:
        value = getattr(network, name)
        assert not value.flags.writeable
        layout = (str(value.dtype), value.shape)
        digest = sha256(repr(layout).encode('ascii'))
        digest.update(np.ascontiguousarray(value).view(np.uint8))
        checksums[name] = digest.hexdigest()
    assert len(network.unique_face_r_gates_map) > 0
    checksums['edge_faces'] = record_fingerprint(network.edge_faces)
    checksums['unique_gates'] = record_fingerprint(
        list(network.unique_face_r_gates_map.items())
    )
    return checksums


def make_substrate(case, xyz, radii, ids, direct):
    outputs = {'simplices', 'neighbors'}
    if direct:
        outputs |= {'neighbor_slots', 'faces', 'edges'}
    start = perf_counter()
    if case == 'separated_gates':
        mesh = trx.triangulate_with_report(
            xyz, tie_policy='symbolic', outputs=outputs
        ).mesh
    else:
        mesh = trx.triangulate(xyz, outputs=outputs)
    mesh_s = perf_counter() - start
    start = perf_counter()
    if direct:
        check_tables(xyz, mesh)
    check_s = perf_counter() - start if direct else 0.0
    network, times = build_substrate(xyz, radii, ids, mesh, direct_tables=direct)
    cells, peers = normalized(mesh.simplices, mesh.neighbors)
    digest = sha256(cells.astype('<i8').tobytes() + peers.astype('<i8').tobytes())
    return network, dict(
        mesh_s=mesh_s,
        check_s=check_s,
        topology_sha256=digest.hexdigest(),
        usable_s=mesh_s + check_s + times['receiver_total'],
        **times,
    )


def inspect(case, network):
    rows = []
    probes = (0.10, 0.14, 0.16) if case == 'separated_gates' else (0.14,)
    for probe in probes:
        query = DFNDQuery(probe_radius=probe, connectivity_policy='shared_faces')
        start = perf_counter()
        result = network.get_topography(
            query=query,
            backend='rust',
            min_size=0,
            workers=1,
        )
        strict_s = perf_counter() - start
        start = perf_counter()
        topo = _topography_from_dfnd_result(None, network, result)
        projection_s = perf_counter() - start
        row = dict(
            probe_nm=probe,
            exact_result=record_fingerprint(result),
            features=dict(Counter(f.feature_type for f in topo.values())),
            strict_s=strict_s,
            projection_s=projection_s,
        )
        if case == 'separated_gates':
            anchors = [
                puw.quantity([x, 0, Fraction(3, 20)], 'nm')
                for x in (Fraction(-2, 5), Fraction(2, 5))
            ]
            row['passage'] = topo.get_point_passage(*anchors, backend='rust')['status']
        rows.append(row)
        del topo, result
    return rows


def compare_graphs(a, b):
    for one, other in zip(a, b, strict=True):
        for key in one.keys() - {'strict_s', 'projection_s'}:
            assert one[key] == other[key], (key, one, other)


def main(case, repeats):
    xyz, radii, ids, pdb_sha = prepare(case, None)
    with open(_native_clipping._load_installed_extension().__file__, 'rb') as binary:
        clipping_sha = file_digest(binary, 'sha256').hexdigest()
    builds = {'rebuild': [], 'handoff': []}
    graphs = {}
    fingerprints = None
    topology_sha = None
    for repeat in range(repeats):
        order = ('rebuild', 'handoff') if repeat % 2 == 0 else ('handoff', 'rebuild')
        for arm in order:
            gc.collect()
            network, sample = make_substrate(case, xyz, radii, ids, arm == 'handoff')
            builds[arm].append(sample)
            current = topology_fingerprint(network)
            if fingerprints is None:
                fingerprints = current
                topology_sha = sample['topology_sha256']
            assert topology_sha == sample['topology_sha256']
            assert fingerprints == current, {
                k: (fingerprints[k], current[k])
                for k in fingerprints
                if fingerprints[k] != current[k]
            }
            if repeat == 0:
                graphs[arm] = inspect(case, network)
                if len(graphs) == 2:
                    compare_graphs(graphs['rebuild'], graphs['handoff'])
            del network
    if case == 'separated_gates':
        assert [r['passage'] for r in graphs['handoff']] == [
            'connected',
            'separate',
            'separate',
        ]
    native = trx.provider_info()
    keys = (
        'mesh_s',
        'check_s',
        'face_tables_s',
        'edge_tables_s',
        'reciprocal_slots_s',
        'receiver_total',
        'usable_s',
    )
    summary = {
        arm: {k: median(r[k] for r in rows) for k in keys}
        for arm, rows in builds.items()
    }
    print(
        json.dumps(
            dict(
                case=case,
                sites=len(xyz),
                pdb_sha256=pdb_sha,
                prepared_sha256=sha256(
                    xyz.astype('<f8').tobytes()
                    + radii.astype('<f8').tobytes()
                    + ids.astype('<i8').tobytes()
                ).hexdigest(),
                trux_native_sha256=native.native_sha256,
                clipping_sha256=clipping_sha,
                topology_sha256=topology_sha,
                snapshots=fingerprints,
                sample=builds,
                summary=summary,
                queries=graphs,
                rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            ),
            sort_keys=True,
        ),
        flush=True,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('--repeats', type=int, default=3)
    args = parser.parse_args()
    main(args.case, args.repeats)
