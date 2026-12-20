"""Profile an ordinary mesh handoff into strict DFND in one isolated process."""

import argparse
import json
import subprocess
import sys
from collections import Counter
from contextlib import ExitStack
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import molsysmt as msm
import numpy as np
from scipy import __version__ as scipy_version
from scipy.spatial import Delaunay

from devtools.reference_validator.model import record_digest
from topomt import delaunay_mesh as mesh_module
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery
from topomt.dfnd import graph as dfnd_module
from topomt.dfnd.api import _topography_from_dfnd_result

ROOT = Path(__file__).resolve().parents[2]
CASES = {
    '3ptb': (
        'topomt/data/CASTp_3.0_server/3ptb.pdb',
        'c079cac40dc56c2e6d62497ae5db47e2510ea9c91aaa539ee68bf0c93aa41dbb',
    ),
    '5cna': (
        '/fast_data_2/MolI/opencastp/local_data/face-id-confirmation-2026-10-21/baseline/inputs/5cna.pdb',
        '820828ca6222c861b3f1ac6db7ba4cace2cbcfba9bb9337784a59a68340939c5',
    ),
    'separated_gates': (
        'topomt/data/systems/synthetic/separated_gates.pdb',
        '643643ccbb4820cbc4e7f19e4b226bba1bad420ffeef06893d37188fd0fe8132',
    ),
}
FACE_SLOTS = np.array(((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)))
EDGE_SLOTS = np.array(((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)))


def provenance(trx):
    """Record the loaded extension and checkout independently."""
    checkout = ROOT.parent / 'trux'
    revision = subprocess.check_output(
        ['git', '-C', str(checkout), 'rev-parse', 'HEAD'], text=True
    ).strip()
    state = subprocess.check_output(
        ['git', '-C', str(checkout), 'status', '--porcelain'], text=True
    ).strip()
    info = trx.provider_info()
    return dict(
        checkout=str(checkout),
        checkout_commit=revision,
        checkout_dirty=bool(state),
        module=trx.__file__,
        provider=info.provider,
        version=info.version,
        native_sha256=info.native_sha256,
        limits=dict(info.limits._asdict()),
    )


def prepare(
    case: str, pdb: Path | None
) -> tuple[np.ndarray, np.ndarray, np.ndarray, str]:
    """Read one fixed frame with the standard DFND non-hydrogen and radius policy."""
    path, digest = CASES[case]
    source = ROOT / path if pdb is None else pdb
    if sha256(source.read_bytes()).hexdigest() != digest:
        raise ValueError('Unexpected PDB bytes')
    ms = msm.convert(str(source), to_form='molsysmt.MolSys', structure_indices=0)
    ids = dfnd_module.DelaunayFlowNetwork._select_atoms(ms, 'all', 'exclude')
    xyz = msm.get(ms, selection=ids, coordinates=True)[0]
    radii = msm.physchem.get_atomic_radius(
        ms, element='atom', selection=ids, definition='vdw'
    )
    return (
        np.ascontiguousarray(puw.get_value(xyz, to_unit='nm'), dtype=np.float64),
        np.asarray(puw.get_value(radii, to_unit='nm'), dtype=np.float64),
        np.asarray(ids, dtype=np.int64),
        digest,
    )


def normalized(cells, neighbors):
    """Normalize cell order and opposite-vertex slots for mesh comparisons."""
    sorted_cells = np.sort(cells, axis=1)
    order = np.lexsort(sorted_cells.T[::-1])
    rows: np.ndarray = np.empty(len(order) + 1, dtype=np.int64)
    rows[order] = np.arange(len(order))
    rows[-1] = -1
    slots = np.argsort(cells[order], axis=1)
    return sorted_cells[order], rows[
        np.take_along_axis(neighbors[order], slots, axis=1)
    ]


def check_tables(xyz, mesh):
    """Check oriented T-Rux slots and the two unique tables before receipt."""
    cells, neighbors, reciprocal = mesh.simplices, mesh.neighbors, mesh.neighbor_slots
    if not (
        cells.ndim == 2
        and cells.shape[1] == 4
        and neighbors.shape == reciprocal.shape == cells.shape
        and (0 <= cells).all()
        and (cells < len(xyz)).all()
        and (-1 <= neighbors).all()
        and (neighbors < len(cells)).all()
        and (-1 <= reciprocal).all()
        and (reciprocal < 4).all()
    ):
        raise ValueError('Invalid T-Rux indices or shapes')
    vertices = xyz[cells]
    if not np.all(np.linalg.det(vertices[:, 1:] - vertices[:, :1]) > 0):
        raise ValueError('Nonpositive simplex orientation in the receiving check')
    faces = np.sort(cells[:, FACE_SLOTS], axis=2)
    edges = np.sort(cells, axis=1)[:, EDGE_SLOTS]
    owners, source_slots = np.nonzero(neighbors >= 0)
    targets = neighbors[owners, source_slots]
    target_slots = reciprocal[owners, source_slots]
    if (
        not np.array_equal(neighbors < 0, reciprocal < 0)
        or not np.array_equal(neighbors[targets, target_slots], owners)
        or not np.array_equal(reciprocal[targets, target_slots], source_slots)
        or not np.array_equal(faces[owners, source_slots], faces[targets, target_slots])
    ):
        raise ValueError('Nonreciprocal mesh incidences')
    for expected, table in ((faces, mesh.faces), (edges, mesh.edges)):
        ids = table.ids
        if not (
            ids.shape == expected.shape[:2]
            and (1 <= ids).all()
            and (ids <= len(table.vertices)).all()
        ):
            raise ValueError('Invalid unique table IDs')
        flat = ids.ravel()
        _, first = np.unique(flat, return_index=True)
        if (
            len(first) != len(table.vertices)
            or not np.all(first[1:] > first[:-1])
            or len(np.unique(table.vertices, axis=0)) != len(table.vertices)
            or not np.array_equal(table.vertices[ids - 1], expected)
        ):
            raise ValueError('Inconsistent unique table or first-appearance order')


def build_substrate(xyz, radii, ids, mesh):
    """Replace only the Qhull output and time the current DFND constructor."""
    times: dict[str, float] = {}

    def received(method, function, points):
        if (
            method != 'qhull'
            or function is not Delaunay
            or not np.array_equal(points, xyz)
        ):
            raise ValueError('Unexpected mesh receiver call')
        return mesh

    def measured(function, key):
        def call(*args, **kwargs):
            start = perf_counter()
            result = function(*args, **kwargs)
            times[key] = times.get(key, 0.0) + perf_counter() - start
            return result

        return call

    with ExitStack() as stack:
        stack.enter_context(patch.object(mesh_module, 'scientific_call', received))
        for module, key in (
            (dfnd_module, 'DelaunayMesh'),
            (dfnd_module, 'tetrahedron_residence_radius_batch'),
            (dfnd_module, 'tetrahedron_solvent_volume_estimate_batch'),
            (dfnd_module, 'face_gate_radius_batch'),
            (dfnd_module, '_face_intrusion_flags'),
        ):
            stack.enter_context(
                patch.object(module, key, measured(getattr(module, key), key))
            )
        start = perf_counter()
        network = dfnd_module.DelaunayFlowNetwork.from_coordinates_and_radii(
            puw.quantity(xyz, 'nm'), puw.quantity(radii, 'nm'), atom_indices=ids
        )
        times['receiver_total'] = perf_counter() - start
    return network, times


def inspect(network, backend, probe):
    """Make a strict graph and expose its public inventory and matching evidence."""
    start = perf_counter()
    result = network.get_topography(
        query=DFNDQuery(probe_radius=probe, connectivity_policy='shared_faces'),
        backend=backend,
        min_size=0,
        workers=1,
    )
    query_s = perf_counter() - start
    start = perf_counter()
    topo = _topography_from_dfnd_result(None, network, result)
    public_s = perf_counter() - start
    graph = topo.dfnd.dfn.region_graph
    keys = {n['id']: n['support_key'] for n in graph['nodes']}
    parts = sorted(
        sorted(keys[i] for i in comp['region_ids']) for comp in graph['components']
    )
    return topo, dict(
        strict_query_s=query_s,
        public_projection_s=public_s,
        public=dict(Counter(f.feature_type for f in topo.values())),
        finite_components=len(parts),
        wet_regions=len(keys),
        openings=len(graph['openings']),
        flat_cells=sum(c['rule'] == 'flat' for c in graph['cells']),
        dry_cells=sum(
            c['rule'] != 'flat' and not c['region_ids'] for c in graph['cells']
        ),
        seams=len(graph['seams']),
        component_support_digest=record_digest(parts),
    )


def main() -> None:
    """Time one exact input and one provider per process."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('--pdb', type=Path)
    parser.add_argument('--provider', choices=('scipy', 'trux'), default='scipy')
    parser.add_argument(
        '--tie-policy', choices=('strict', 'symbolic'), default='strict'
    )
    parser.add_argument('--clipping', choices=('python', 'rust'), default='rust')
    parser.add_argument('--mesh-only', action='store_true')
    args = parser.parse_args()
    identity = dict(
        python=sys.version.split()[0], scipy=scipy_version, provider=args.provider
    )
    if args.provider == 'trux':
        import trux as trx

        identity.update(provenance(trx))
    print(json.dumps(identity), flush=True)
    start = perf_counter()
    xyz, radii, ids, digest = prepare(args.case, args.pdb)
    print(
        json.dumps(
            dict(
                case=args.case,
                pdb_sha256=digest,
                sites=len(xyz),
                prepare_s=perf_counter() - start,
                prepared_sha256=sha256(
                    xyz.astype('<f8').tobytes()
                    + radii.astype('<f8').tobytes()
                    + ids.astype('<i8').tobytes()
                ).hexdigest(),
            )
        ),
        flush=True,
    )
    start = perf_counter()
    if args.provider == 'trux':
        try:
            mesh, report = trx.triangulate_with_report(
                xyz,
                profile='topology',
                execution='cpu',
                threads=1,
                tie_policy=args.tie_policy,
            )
        except (trx.GeometryError, trx.EngineError) as exc:
            rows = list(map(int, exc.site_indices))
            print(
                json.dumps(
                    dict(
                        status='declined',
                        code=exc.code,
                        site_rows=rows,
                        source_ids=ids[rows].tolist(),
                    )
                ),
                flush=True,
            )
            return
        elapsed = perf_counter() - start
        check_tables(xyz, mesh)
        events = len(report.events)
    else:
        mesh = Delaunay(xyz)
        elapsed = perf_counter() - start
        events = None
    cells, neighbors = normalized(mesh.simplices, mesh.neighbors)
    print(
        json.dumps(
            dict(
                mesh_s=elapsed,
                tetrahedra=len(cells),
                hull_faces=int(np.count_nonzero(neighbors < 0)),
                topology_sha256=sha256(
                    cells.astype('<i8').tobytes() + neighbors.astype('<i8').tobytes()
                ).hexdigest(),
                tie_events=events,
                tie_policy=args.tie_policy if events is not None else 'qhull_defaults',
            )
        ),
        flush=True,
    )
    if args.mesh_only:
        return
    network, times = build_substrate(xyz, radii, ids, mesh)
    print(json.dumps(dict(substrate_s=times)), flush=True)
    for probe in (0.1, 0.14, 0.16) if args.case == 'separated_gates' else (0.14,):
        topo, row = inspect(network, args.clipping, probe)
        if args.case == 'separated_gates':
            points = [
                puw.quantity([x, 0, Fraction(3, 20)], 'nm')
                for x in (Fraction(-2, 5), Fraction(2, 5))
            ]
            row['anchor_passage'] = topo.get_point_passage(
                *points, backend=args.clipping
            )['status']
        print(
            json.dumps(dict(probe_nm=probe, clipping=args.clipping, **row)), flush=True
        )


if __name__ == '__main__':
    main()
