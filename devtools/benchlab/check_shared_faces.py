"""Replay the native strict DFN against the independent geometric reference."""

import argparse
import json
import resource
import sqlite3
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import cycle, islice
from pathlib import Path
from time import perf_counter

import numpy as np
import pyunitwizard as puw

import topomt as tpm
from devtools.benchlab.ball_study import receive
from devtools.reference_validator.model import (
    Atom,
    Model,
    Tetrahedron,
    decode_point,
    point,
)
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from topomt.dfnd import DFNDQuery
from topomt.dfnd.core.probe_regions import ProbeAtlas

ROOT = Path(__file__).resolve().parents[2]


def check_catalog():
    db_path = ROOT / 'devguide/DFND/corrections/tetrahedra.sqlite3'
    count: Counter[str] = Counter()
    with sqlite3.connect(db_path.as_uri() + '?mode=ro&immutable=1', uri=True) as db:
        for cid, vertices, raw in db.execute(
            'SELECT id,vertices,model_nm FROM cell ORDER BY id'
        ):
            model = Model.from_record(json.loads(raw))
            ids = tuple(map(int, vertices.split('-')))
            serials = [a.source_id for a in model.atoms]
            local = tuple(sorted(serials.index(i) for i in ids))
            atlas = ProbeAtlas(
                [a.center for a in model.atoms],
                [a.radius for a in model.atoms],
                model.probe,
            )
            rule, regions = atlas.regions(local, atlas.planes(local))
            actual = [
                sorted(
                    (
                        tuple(sorted(serials[i] for i in f)),
                        tuple(Fraction(v, atlas.scale) for v in x),
                    )
                    for f, x in ports
                )
                for _, ports in regions
            ]
            expected: dict[int, list[tuple[tuple[int, ...], tuple[Fraction, ...]]]] = {
                r: []
                for (r,) in db.execute(
                    'SELECT region_id FROM region WHERE cell_id=?', (cid,)
                )
            }
            for face, witness, rid in db.execute(
                'SELECT vertices,witness_nm,region_id FROM piece WHERE cell_id=? AND dimension=2',
                (cid,),
            ):
                expected[rid].append(
                    (
                        tuple(map(int, face.split('-'))),
                        decode_point(json.loads(witness)),
                    )
                )
            if sorted(actual) != sorted(sorted(g) for g in expected.values()):
                raise ValueError(
                    f'Region-to-patch reference mismatch in catalog row {cid}'
                )
            count[rule] += 1
    return {
        'catalog_sha256': sha256(db_path.read_bytes()).hexdigest(),
        'matched_profiles': sum(count.values()),
        'rules': count,
    }


def reference_partition(topo, digest):
    """Check node membership and ownership of every face of every hull opening."""
    net = topo.dfnd.network
    g = topo.dfnd.dfn.region_graph
    atoms = tuple(
        Atom(int(i), point(x.tolist()), Fraction(float(r)))
        for i, x, r in zip(
            net.atom_indices_map, net.atom_coords, net.atom_radii, strict=True
        )
    )
    first = next(c['tetrahedron_id'] for c in g['cells'] if c['rule'] != 'flat')
    domain = Tetrahedron(tuple(atoms[i].center for i in net.tetra_atoms[first]))
    model = Model(
        atoms,
        Fraction(topo.dfnd.dfn.query.probe_radius),
        domain,
        digest,
        interpretation='received_binary64_nm',
    ).with_center_hull()
    return check_witness_partitions(
        g, CheckedTopology(model, topology_certificate(model))
    )


def check_witness_partitions(
    graph: dict, checked: CheckedTopology, *, assignment: dict | None = None
) -> dict[str, int]:
    """Compare the partitions and optionally retain the checked owner of each witness."""
    tagged = [(('region', n['id']), n['witness_nm']) for n in graph['nodes']]
    tagged += [
        (('boundary', p['id']), p['witness_nm'])
        for p in graph['patches']
        if p['on_hull']
    ]
    locations = {}
    for start in range(0, len(tagged), 32):
        batch = tagged[start : start + 32]
        anchors = {
            str(i): point([Fraction(v) for v in x]) for i, (_, x) in enumerate(batch)
        }
        found = checked.query_anchors(anchors=anchors, pairs=[])['locations']
        for i, (key, _) in enumerate(batch):
            location = found[str(i)]
            if location['point_state'] != 'free':
                raise ValueError(f'Native witness is not strictly free: {key}')
            locations[key] = location
    for field, tag, ref_field, member_field, ref_count in (
        ('components', 'region', 'region_id', 'region_ids', 'n_components'),
        (
            'openings',
            'boundary',
            'boundary_patch_id',
            'patch_ids',
            'n_boundary_patches',
        ),
    ):
        expected = defaultdict(set)
        for (kind, member), row in locations.items():
            if kind == tag:
                expected[row[ref_field]].add(member)
        if (
            None in expected
            or len(expected) != checked.result[ref_count]
            or {frozenset(g) for g in expected.values()}
            != {frozenset(r[member_field]) for r in graph[field]}
        ):
            raise ValueError(
                f'Whole-hull {field} partition differs from the independent checker'
            )
    for p in graph['patches']:
        if p['on_hull']:
            owner = locations['region', p['region_ids'][0]]['region_id']
            if owner != locations['boundary', p['id']]['region_id']:
                raise ValueError('Hull patch belongs to a different reference region')
    if assignment is not None:
        assignment.update(
            regions={
                str(i): v['region_id']
                for (kind, i), v in locations.items()
                if kind == 'region'
            },
            patches={
                str(i): v['boundary_patch_id']
                for (kind, i), v in locations.items()
                if kind == 'boundary'
            },
        )
    return {
        'checked_node_witnesses': len(graph['nodes']),
        'checked_hull_face_witnesses': len(tagged) - len(graph['nodes']),
        'reference_regions': checked.result['n_components'],
        'reference_openings': checked.result['n_boundary_patches'],
    }


def graph_signature(graph):
    """Compare physical incidences allowing different interior representatives."""

    def port(i):
        patch = graph['patches'][i]
        return tuple(patch['atom_indices']), tuple(patch['witness_nm'])

    local = [
        (
            tuple(graph['cells'][n['tetrahedron_id']]['atom_indices']),
            tuple(sorted(port(i) for i in n['patch_ids'])),
        )
        for n in graph['nodes']
    ]
    return (
        sorted(local),
        sorted(
            tuple(sorted(local[i] for i in c['region_ids']))
            for c in graph['components']
        ),
        sorted(
            tuple(sorted(port(i) for i in o['patch_ids'])) for o in graph['openings']
        ),
    )


def check_system(
    name,
    probe,
    check_reference,
    compare_spatial=False,
    compare_local=False,
    compare_workers=False,
    rust_library=None,
    worker_layout='contiguous',
):
    import molsysmt as msm

    if name in ('argon_tube', 'mixed_tube'):
        case = ROOT / 'docs/content/benchlab/synthetic/straight_tube_narrow_dense'
        received = receive(case, probe)
        system = received.input_context.recover_molecular_system()
        if name == 'mixed_tube':
            elements = list(
                islice(
                    cycle(('C', 'N', 'O', 'S')), len(received.dfnd.network.atom_coords)
                )
            )
            msm.set(system, element='atom', atom_type=elements)
    else:
        system = str(tpm.systems[name][name + '.pdb'])
    query = DFNDQuery(
        probe_radius=puw.quantity(probe, 'angstroms'),
        connectivity_policy='shared_faces',
    )
    start = perf_counter()
    topo = tpm.get_topography(system, method='dfnd', query=query, backend='python')
    elapsed = perf_counter() - start
    net = topo.dfnd.network
    digest = sha256(
        np.asarray(net.atom_coords, dtype='<f8').tobytes()
        + np.asarray(net.atom_radii, dtype='<f8').tobytes()
    ).hexdigest()
    graph = topo.dfnd.dfn.region_graph
    components = topo.dfnd.dfn.components.wet
    parents = [f for f in topo.features.values() if hasattr(f, 'region_ids')]
    if {f.component_key for f in parents} != {
        c['component_key'] for c in graph['components']
    }:
        raise ValueError('Public promotion lost a region component')
    row = dict(
        system=name,
        coordinates_radii_nm_sha256=digest,
        probe_nm=query.probe_radius,
        atoms=len(net.atom_coords),
        tetrahedra=len(graph['cells']),
        counts=dict(
            sorted(
                Counter(
                    len(c['region_ids']) for c in graph['cells'] if c['rule'] != 'flat'
                ).items()
            )
        ),
        regions=len(components),
        openings=len(graph['openings']),
        families=[c.family for c in components],
        full_public_seconds=round(elapsed, 4),
        peak_public_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        **graph['work'],
    )
    print(json.dumps(row, sort_keys=True), flush=True)
    if rust_library is not None:
        from devtools.benchlab.rust_clipping import native_clipping

        times = []
        with native_clipping(rust_library):
            for _ in range(3):
                start = perf_counter()
                accelerated = tpm.get_topography(
                    system, method='dfnd', query=query, backend='python'
                )
                times.append(round(perf_counter() - start, 4))
                if graph != accelerated.dfnd.dfn.region_graph or {
                    f.source_id for f in topo.features.values()
                } != {f.source_id for f in accelerated.features.values()}:
                    raise ValueError(
                        'Rust clipping changed the native graph or public feature identities'
                    )
        print(
            json.dumps(
                dict(system=name, matched_rust=True, full_public_rust_seconds=times)
            ),
            flush=True,
        )
    if compare_workers:
        from devtools.benchlab.dfn_frame_workers import measure

        print(
            json.dumps(
                dict(
                    system=name,
                    frame_workers=measure(
                        system, query, graph, rust_library, layout=worker_layout
                    ),
                )
            ),
            flush=True,
        )
    if compare_local:
        from statistics import median

        policies = ['local_capacity', 'shared_faces']
        policy_times: dict[str, list[float]] = {policy: [] for policy in policies}
        for order in (policies, policies[::-1], policies):
            for policy in order:
                configured = query.replace(connectivity_policy=policy)
                start = perf_counter()
                result = tpm.get_topography(
                    system, method='dfnd', query=configured, backend='python'
                )
                policy_times[policy].append(round(perf_counter() - start, 4))
                if policy == 'shared_faces' and graph_signature(
                    result.dfnd.dfn.region_graph
                ) != graph_signature(graph):
                    raise ValueError('Repeated strict query differs')
        print(
            json.dumps(
                dict(
                    system=name,
                    full_public_seconds_per_policy=policy_times,
                    median_seconds={k: median(v) for k, v in policy_times.items()},
                )
            ),
            flush=True,
        )
    if compare_spatial:
        from unittest.mock import patch

        start = perf_counter()
        with patch.object(ProbeAtlas, 'regions', ProbeAtlas.spatial_regions):
            full = tpm.get_topography(
                system, method='dfnd', query=query, backend='python'
            )
        spatial_seconds = perf_counter() - start
        if graph_signature(graph) != graph_signature(full.dfnd.dfn.region_graph):
            raise ValueError('Always-spatial and adaptive constructions disagree')
        print(
            json.dumps(
                dict(
                    system=name,
                    matched_spatial=True,
                    full_public_spatial_seconds=round(spatial_seconds, 4),
                    peak_spatial_rss_kib=resource.getrusage(
                        resource.RUSAGE_SELF
                    ).ru_maxrss,
                )
            ),
            flush=True,
        )
    if check_reference:
        start = perf_counter()
        print(
            json.dumps(
                dict(
                    system=name,
                    **reference_partition(topo, digest),
                    reference_seconds=round(perf_counter() - start, 4),
                ),
                sort_keys=True,
            ),
            flush=True,
        )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        'system',
        choices=[
            'catalog',
            'regular_tetrahedron',
            'separated_gates',
            'parallel_passages',
            'twin_hexagonal_pores',
            'argon_tube',
            'mixed_tube',
        ],
    )
    parser.add_argument(
        '--probe', type=float, default=1.4, help='probe radius in angstroms'
    )
    parser.add_argument('--check-reference', action='store_true')
    parser.add_argument(
        '--compare-spatial',
        action='store_true',
        help='time a complete public query with every solid cell resolved in 3D',
    )
    parser.add_argument(
        '--compare-local',
        action='store_true',
        help='measure three full public queries per policy on the identical model',
    )
    parser.add_argument(
        '--compare-workers',
        action='store_true',
        help='compare serial and two workers on one complete frame',
    )
    parser.add_argument(
        '--rust-library',
        type=Path,
        help='compare the explicit experimental Rust clipping extension',
    )
    parser.add_argument(
        '--worker-layout',
        choices=('contiguous', 'spatial', 'shared'),
        default='contiguous',
    )
    args = parser.parse_args()
    if args.system == 'catalog':
        if args.rust_library:
            from devtools.benchlab.rust_clipping import native_clipping

            with native_clipping(args.rust_library):
                print(json.dumps(check_catalog(), sort_keys=True))
        else:
            print(json.dumps(check_catalog(), sort_keys=True))
    else:
        check_system(
            args.system,
            args.probe,
            args.check_reference,
            args.compare_spatial,
            args.compare_local,
            args.compare_workers,
            args.rust_library,
            args.worker_layout,
        )
