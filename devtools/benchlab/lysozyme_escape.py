"""Check fixed 2LYZ escape bounds and paths through the atomic-center hull."""

import argparse
import json
from hashlib import sha256
from importlib.resources import files
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Literal
from zipfile import ZipFile

from devtools.benchlab.catalog_topology import _received_model
from devtools.benchlab.depression_install import verify_files
from devtools.benchlab.folded_course_transfer import triangle_distance2
from devtools.benchlab.molecular_mouth_pilot import _continuous_route
from devtools.benchlab.static_molecular_panel import (
    CASES,
    MOLECULAR,
    Point,
    _capture,
    _position,
    _read_pilot,
    _xyz,
    arrays_digest,
    clearance,
)
from devtools.reference_validator.model import Model, point, record_digest
from devtools.reference_validator.verify.polytope import _cross, _dot
from topomt import pyunitwizard as puw

PROBES = (1.4, 1.4281, 1.4282, 1.5, 1.65, 1.9745, 1.9746)
SITES = ('A', 'B')
STUDY = MOLECULAR / '2lyz'
SCHEMA = 'topomt.benchlab.lysozyme-escape/1'
Backend = Literal['rust', 'python', 'auto']


def fixed_points() -> tuple[list[Point], Point, dict]:
    """Read the archived sites and exact common exterior witness."""
    pilot = _read_pilot('2lyz')
    (row,) = pilot['external_comparison']
    routes = row['mouth_witness_passage']
    ends = [r['checked_polyline_nm'][-1] for r in routes['common_hull_patch']['paths']]
    if ends[0] != ends[1]:
        raise ValueError('Expected one archived hull exit')
    return list(map(_xyz, routes['anchors_nm'])), _xyz(ends[0]), row


def archive_path():
    """Resolve the installed or source 2LYZ ZIP through package resources."""
    return files('topomt.data').joinpath(CASES['2lyz'][0], '2lyz.zip')


def extract_pdb(folder: Path) -> Path:
    """Extract and verify the archived source PDB before any calculation."""
    pdb = folder / '2lyz.pdb'
    with archive_path().open('rb') as stream, ZipFile(stream) as archive:
        source = archive.read(pdb.name)
    if sha256(source).hexdigest() != CASES['2lyz'][1]:
        raise ValueError('Archived 2LYZ input changed')
    pdb.write_bytes(source)
    return pdb


def certify_exit(model: Model, path: list[Point], ids: list[int]) -> dict:
    """Verify a free polyline and an outward continuation past all center sites."""
    atoms = {a.source_id: a.center for a in model.atoms}
    a, b, c = (atoms[i] for i in ids)

    def minus(x, y):
        return point([i - j for i, j in zip(x, y, strict=True)])

    normal = _cross(minus(b, a), minus(c, a))
    if not any(normal) or triangle_distance2(path[-1], a, b, c) != 0:
        raise ValueError('The route endpoint is absent from a nondegenerate triangle')
    slacks = [_dot(normal, minus(x, a)) for x in atoms.values()]
    if max(slacks) > 0 > min(slacks) or max(slacks) == min(slacks):
        raise ValueError('Exit triangle lacks a supporting plane')
    if max(slacks) > 0:
        normal = point([-v for v in normal])
    route = clearance(model, path)
    if route['fit'] != 'free':
        raise ArithmeticError('The exit route overlaps an expanded atom')
    # A displacement along the outward normal from the plane increases
    # distance to all selected centers, so the route extends to infinity.
    return dict(
        points_nm=[list(map(str, p)) for p in path],
        source_triangle=ids,
        outward_normal=list(map(str, normal)),
        clearance=route,
    )


def escape_interval(fit: list[float], paths: list[list[float]]) -> list[float]:
    """Combine an independent fixed-start upper bound with proved exit routes."""
    lower = max(r[0] for r in paths)
    if lower > fit[1]:
        raise ArithmeticError('An escape certificate exceeds the point fit bound')
    return [lower, fit[1]]


def _public_capacity(topo, fid, path, checked):
    desc = topo.get_feature_route_clearance(
        fid, puw.quantity([list(p) for p in path], 'nm')
    )
    interval = desc['capacity_interval']
    if desc['status'] != 'measured' or interval is None:
        raise ArithmeticError('Public route capacity is unavailable for a checked path')
    bounds = [float(puw.get_value(q, to_unit='angstroms')) for q in interval]
    if bounds[0] > checked['limit_A'][1] or bounds[1] < checked['limit_A'][0]:
        raise ArithmeticError('Public and independent route bounds disagree')
    return dict(
        method=desc['method'],
        limit_A=bounds,
        endpoint_opening_ids=desc['endpoint_opening_ids'],
    )


def _original_trials(topo, model, anchors, exterior, paper, points):
    routes = paper['mouth_witness_passage']
    chord = clearance(model, anchors)
    path = list(map(_xyz, routes['interior_detour_nm']))
    detour = clearance(model, path)
    if (
        chord['fit'] != 'overlap'
        or detour['fit'] != 'free'
        or [path[0], path[-1]] != anchors
    ):
        raise ArithmeticError('The chord and verified detour changed')
    detour['public'] = _public_capacity(topo, points[0]['feature_id'], path, detour)
    trials = []
    for pos, trial, observed in zip(
        anchors, routes['common_hull_patch']['paths'], points, strict=True
    ):
        p = list(map(_xyz, trial['checked_polyline_nm']))
        if p[0] != pos or p[-1] != exterior or observed['opening_ids'] != [15]:
            raise ArithmeticError('An archived route lost its endpoints or opening')
        faces = paper['dfnd_openings']['15']
        coords = {a.source_id: a.center for a in model.atoms}
        triangle = next(
            f
            for f in faces
            if triangle_distance2(exterior, *(coords[i] for i in f)) == 0
        )
        reference = certify_exit(model, p, triangle)
        reference['public'] = _public_capacity(
            topo, observed['feature_id'], p, reference['clearance']
        )
        trials.append(reference)
    return dict(chord=chord, detour=detour, original_exit_paths=trials)


def _try_exit(topo, model, anchor, observed, backend):
    graph = topo.dfnd.dfn.region_graph
    for oid in observed['opening_ids']:
        opening = graph['openings'][oid - 1]
        for i in opening['patch_ids'][:6]:
            patch = graph['patches'][i]
            end = _xyz(patch['witness_nm'])
            passage = topo.get_point_passage(
                puw.quantity(list(anchor), 'nm'),
                puw.quantity(list(end), 'nm'),
                backend=backend,
            )
            candidate = _continuous_route(model, graph, passage['route'], anchor, end)
            if candidate is not None:
                row = certify_exit(
                    model, list(map(_xyz, candidate)), patch['atom_indices']
                )
                return dict(**row, opening_id=oid, patch_id=i)
    return None


def run(backend: Backend = 'rust', *, target: Path | None = None) -> dict:
    """Replay the molecular sweep and verify complete exit-path candidates."""
    archived = archive_path()
    if target is not None:
        from topomt_dfnd_rust import _dfn_clip

        import topomt as tpm

        verify_files(
            target,
            Path(tpm.__file__),
            Path(_dfn_clip.__file__),
            Path(str(archived)),
            sha256(archived.read_bytes()).hexdigest(),
        )
    pilot = _read_pilot('2lyz')
    anchors, exterior, paper = fixed_points()
    _, source, selection, _ = CASES['2lyz']
    cuts: list[dict] = []
    with TemporaryDirectory(prefix='topomt-lysozyme-escape-') as folder:
        pdb = extract_pdb(Path(folder))
        for radius in PROBES:
            topo = _capture(pdb, selection, backend, radius)
            if arrays_digest(topo.dfnd.network) != pilot['input_arrays_sha256']:
                raise ArithmeticError('The archived 2LYZ preparation changed')
            model = _received_model(topo.dfnd, source)
            rows = [_position(topo, model, p, backend) for p in anchors]
            if any(r['hull'] != 'interior' for r in rows):
                raise ArithmeticError('A fixed site left the atomic-center hull')
            if radius == PROBES[0]:
                references = _original_trials(
                    topo, model, anchors, exterior, paper, rows
                )
            for p, row in zip(anchors, rows, strict=True):
                row['independent_exit'] = _try_exit(topo, model, p, row, backend)
            cuts.append(dict(probe_A=radius, points=rows))
    summaries = {}
    for name, base in zip(SITES, references['original_exit_paths'], strict=True):
        idx = SITES.index(name)
        entries = [cut['points'][idx] for cut in cuts]
        status = [r['access'] for r in entries]
        permitted = {'open': 0, 'enclosed': 1, 'excluded': 2}
        if [permitted[s] for s in status] != sorted(permitted[s] for s in status):
            raise ArithmeticError('Increasing probe radii reopened an excluded path')
        all_paths = [
            base,
            *[r['independent_exit'] for r in entries if r['independent_exit']],
        ]
        best = max(
            range(len(all_paths)), key=lambda i: all_paths[i]['clearance']['limit_A'][0]
        )
        summaries[name] = dict(
            fit_interval_A=entries[0]['limit_A'],
            escape_interval_A=escape_interval(
                entries[0]['limit_A'], [p['clearance']['limit_A'] for p in all_paths]
            ),
            best_exit=all_paths[best],
        )
    return dict(
        schema=SCHEMA,
        case='2lyz',
        input_arrays_sha256=pilot['input_arrays_sha256'],
        pdb_sha256=source,
        archive_sha256=sha256(archived.read_bytes()).hexdigest(),
        references=references,
        cuts=cuts,
        independently_bounded=summaries,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend', choices=('auto', 'python', 'rust'), default='rust')
    parser.add_argument('--output', type=Path)
    parser.add_argument('--installed', type=Path)
    args = parser.parse_args()
    if args.output and (args.output.exists() or args.installed):
        parser.error('Use a fresh destination for a source receipt')
    row = run(args.backend, target=args.installed)
    if args.output:
        with args.output.open('x') as handle:
            json.dump(row, handle, indent=2, sort_keys=True)
            handle.write('\n')
    elif record_digest(row) != record_digest(
        json.loads((STUDY / 'escape_v1.json').read_text())
    ):
        raise ArithmeticError('The archived escape study changed')
    print(
        '2LYZ escape',
        record_digest(row),
        {
            site: item['escape_interval_A']
            for site, item in row['independently_bounded'].items()
        },
    )
