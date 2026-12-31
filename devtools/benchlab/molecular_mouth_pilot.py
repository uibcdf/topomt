"""Register exact DFND mouth charts and compare named OpenCASTp supports."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from importlib.resources import files
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from zipfile import ZipFile

import numpy as np

import topomt as tpm
from devtools.benchlab.catalog_topology import _received_model
from devtools.benchlab.mouth_chart_transfer import charts_for
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify.geometry import contains, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd.region_graph import _probe_atlas

CASES = {
    '2pk4': (
        'CASTp_3.0_server',
        '491d6fc18883b7b3f82c8b9c85023129a7390c7120ba94eb16b199801f2ee1c1',
        'all',
        745,
    ),
    '1crn': (
        'CASTpFold_server',
        '123b2f8cfb5d60f0d176aac05ff7938a007cc49a14308a24062de898489b9d44',
        'all',
        327,
    ),
    '2lyz': (
        'CASTpFold_server',
        '4ed087248c4344e1fac9a6d1c94b6c4cfcdec654c9f2a7c1909e6c5ce6ab82d1',
        'molecule_type == "protein"',
        1001,
    ),
}


def _charts(topo):
    rows = []
    for feature in topo.values():
        if feature.feature_type not in ('pocket', 'channel', 'groove', 'cleft'):
            continue
        openings = charts_for(topo, feature.feature_id)
        rows.append(
            dict(
                feature_id=feature.feature_id,
                openings={
                    oid: [
                        dict(
                            row,
                            offset_nm=str(row['offset_nm']),
                            polygon_nm=[list(map(str, p)) for p in row['polygon_nm']],
                        )
                        for row in charts
                    ]
                    for oid, charts in openings.items()
                },
            )
        )
    return rows


def _comparison(topo, system, pdb_sha):
    from opencastp import analyze  # type: ignore[import-untyped]

    data = topo.dfnd
    net, graph = data.network, data.dfn.region_graph
    probe = data.dfn.query.probe_radius
    result = analyze(
        net.atom_coords,
        net.atom_radii,
        atom_indices=net.atom_indices_map,
        length_unit='nm',
        probe_radius=probe,
        pocket_definition='literature',
        backend='python',
        workers=1,
    )
    atlas = _probe_atlas(net, probe, 'python')
    lookup = _AnchorLookup(data, graph, atlas)
    by_support = {
        tuple(sorted(c['atom_indices'])): c for c in graph['cells'] if c['region_ids']
    }
    local_id = {int(a): i for i, a in enumerate(net.atom_indices_map)}
    rows = []
    for feature in result.features:
        mouth_count = feature['n_mouths']
        if (system == '1crn' and mouth_count != 0) or (
            system == '2lyz' and mouth_count < 2
        ):
            continue
        source_id = feature['source_id']
        tets = result.geometry.mesh.simplex_atom_indices[feature['tetrahedron_indices']]
        supports = [
            tuple(sorted(map(int, result.geometry.atom_indices_map[ids])))
            for ids in tets
        ]
        counts = Counter()
        witnesses = []
        for atoms in supports:
            cell = by_support.get(atoms)
            if cell is None:
                continue
            owners = set()
            for i in cell['region_ids']:
                node = graph['nodes'][i]
                owners.add(node['component_id'])
                if system == '1crn':
                    witness = point(tuple(map(Fraction, node['witness_nm'])))
                    carrier = Tetrahedron(
                        tuple(point(net.atom_coords[local_id[a]]) for a in atoms)
                    )
                    answer = lookup.locate(witness)
                    if (
                        answer['fit'] != 'free'
                        or cell['tetrahedron_id'] not in answer['tetrahedron_ids']
                        or not contains(carrier, witness)
                    ):
                        raise ArithmeticError('Shared support witness did not register')
                    witnesses.append(dict(carrier=atoms, location=answer))
            counts.update(owners)
        dfnd_openings = {
            opening['id']: [
                graph['patches'][pid]['atom_indices'] for pid in opening['patch_ids']
            ]
            for opening in graph['openings']
            if opening['component_id'] in counts
        }
        mouths = []
        for mouth in feature['mouths']:
            faces = result.mouth_atom_triplets(source_id, mouth['id'])
            memberships = []
            for face in faces:
                atoms = tuple(sorted(local_id[a] for a in face))
                points = atlas.support(atoms).pieces
                located = [
                    lookup.locate(tuple(map(Fraction, atlas.witnesses_nm(p))))
                    for p in points
                ]
                memberships.append(dict(source_atoms=sorted(face), locations=located))
            mouths.append(dict(mouth_id=mouth['id'], triangles=memberships))
        passage = _mouth_passage(topo, mouths, pdb_sha) if len(mouths) == 2 else None
        rows.append(
            dict(
                feature=source_id,
                support_count=len(supports),
                shared_carriers_by_component=dict(counts),
                dfnd_openings=dfnd_openings,
                registered_witnesses=witnesses,
                opencastp_mouths=mouths,
                mouth_witness_passage=passage,
            )
        )
    if not rows:
        raise RuntimeError('The named external feature is absent in the replay')
    return rows


def _continuous_route(model, graph, route, start, end):
    """Try the recorded patch and region witnesses, checking every segment."""
    if route is None:
        return None
    portals = []
    for step in route['crossings']:
        sid = step['seam_id']
        crossing = (
            graph['seams'][sid]
            if sid is not None
            else graph['patches'][step['patch_ids'][0]]
        )
        portals.append(point(list(map(Fraction, crossing['witness_nm']))))
    vertices = [start]
    pieces = zip(route['region_ids'], pairwise([start, *portals, end]), strict=True)
    for node, (a, b) in pieces:
        if not segment_is_free(model, a, b):
            middle = point(list(map(Fraction, graph['nodes'][node]['witness_nm'])))
            if not segment_is_free(model, a, middle) or not segment_is_free(
                model, middle, b
            ):
                return None
            vertices.append(middle)
        vertices.append(b)
    return [list(map(str, p)) for p in vertices]


def _interior_detour(model, paths, first, second):
    forward, reverse = [trial['checked_polyline_nm'] for trial in paths]
    if forward is None or reverse is None:
        return None
    vertices = [point(list(map(Fraction, p))) for p in forward[1:] + reverse[-2:0:-1]]
    # Blend every intermediate vertex towards the strictly interior first
    # endpoint. Convexity keeps the entire nudged polyline strictly inside.
    # Test clearance again, including the two unchanged endpoint segments.
    for k in range(1, 17):
        blend = Fraction(1, 1 << k)
        route = [
            first,
            *[
                point(tuple((1 - blend) * x + blend * y for x, y in zip(p, first)))
                for p in vertices
            ],
            second,
        ]
        if all(segment_is_free(model, a, b) for a, b in pairwise(route)):
            return [list(map(str, p)) for p in route]
    return None


def _mouth_passage(topo, mouths, pdb_sha):
    candidates = [
        [
            loc
            for triangle in mouth['triangles']
            for loc in triangle['locations']
            if loc['hull'] == 'interior' and loc['component_id'] is not None
        ]
        for mouth in mouths
    ]
    if not all(candidates):
        return dict(status='unresolved', reason='Missing strictly located witnesses')
    a, b = (tuple(map(Fraction, rows[0]['anchor_nm'])) for rows in candidates)
    model = _received_model(topo.dfnd, pdb_sha)
    # The located endpoints certify hull membership. The atomic-center
    # hull is convex, so the independent segment test needs only the atoms.
    graph = topo.dfnd.dfn.region_graph

    def trial(start, end):
        answer = topo.get_point_passage(
            puw.quantity(list(start), 'nm'),
            puw.quantity(list(end), 'nm'),
            backend='python',
        )
        return dict(
            status=answer['status'],
            anchors_nm=[list(map(str, start)), list(map(str, end))],
            straight_segment_clear=segment_is_free(model, start, end),
            checked_polyline_nm=_continuous_route(
                model, graph, answer['route'], start, end
            ),
        )

    result = trial(a, b)
    openings = {row['id'] for row in candidates[0][0]['openings']} & {
        row['id'] for row in candidates[1][0]['openings']
    }
    if len(openings) == 1:
        (oid,) = openings
        patch = graph['openings'][oid - 1]['patch_ids'][0]
        target = point(list(map(Fraction, graph['patches'][patch]['witness_nm'])))
        paths = [trial(a, target), trial(b, target)]
        result['common_hull_patch'] = dict(id=oid, patch_id=patch, paths=paths)
        if result['checked_polyline_nm'] is None:
            result['interior_detour_nm'] = _interior_detour(model, paths, a, b)
    return result


def run(system: str, comparator_revision: str | None = None) -> dict:
    """Replay a pinned molecular input with the current strict SciPy route."""
    archive_dir, expected_sha, selection, atom_count = CASES[system]
    with (
        files('topomt.data').joinpath(archive_dir, f'{system}.zip').open('rb') as handle
    ):
        with ZipFile(handle) as archive:
            source = archive.read(f'{system}.pdb')
    if sha256(source).hexdigest() != expected_sha:
        raise ValueError('The archived input changed')
    with TemporaryDirectory(prefix='topomt-mouth-protein-') as directory:
        pdb = Path(directory) / f'{system}.pdb'
        pdb.write_bytes(source)
        start = perf_counter()
        topo = tpm.get_topography(
            str(pdb),
            method='dfnd',
            backend='python',
            workers=1,
            selection=selection,
            connectivity_policy='shared_faces',
            probe_radius=puw.quantity(1.4, 'angstroms'),
        )
        dfnd_seconds = perf_counter() - start
    net = topo.dfnd.network
    if len(net.atom_coords) != atom_count:
        raise ValueError('The prepared atom count changed')
    arrays = sha256()
    for arr, dtype in (
        (net.atom_indices_map, '<i8'),
        (net.atom_coords, '<f8'),
        (net.atom_radii, '<f8'),
    ):
        arrays.update(np.asarray(arr, dtype=dtype, order='C').tobytes())
    return dict(
        schema='topomt.benchlab.molecular-mouth-pilot/1',
        system=system,
        pdb_sha256=expected_sha,
        input_arrays_sha256=arrays.hexdigest(),
        selection=selection,
        atoms=atom_count,
        probe_nm=topo.dfnd.dfn.query.probe_radius,
        result_key=topo.dfnd.dfn.parameters['result_key'],
        dfnd_seconds=dfnd_seconds,
        charts=_charts(topo) if system == '2pk4' else [],
        comparator_revision=comparator_revision,
        external_comparison=_comparison(topo, system, expected_sha)
        if comparator_revision
        else [],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--comparator-revision')
    args = parser.parse_args()
    if args.case != '2pk4' and not args.comparator_revision:
        parser.error('Record the revision of the OpenCASTp source on the Python path')
    with args.output.open('x') as outfile:
        json.dump(
            run(args.case, args.comparator_revision), outfile, sort_keys=True, indent=2
        )
        outfile.write('\n')
