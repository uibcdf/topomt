"""Recheck spatial comparisons without installing either external provider."""

import json
from fractions import Fraction as F
from hashlib import sha256
from importlib.resources import files
from itertools import combinations, pairwise
from zipfile import ZipFile

import molsysmt as msm
import numpy as np
from scipy.spatial import ConvexHull, Delaunay

from devtools.benchlab import separated_gates_matched as gates
from devtools.benchlab.catalog_topology import STUDIES
from devtools.benchlab.folded_course_transfer import triangle_distance2
from devtools.benchlab.molecular_mouth_pilot import CASES
from devtools.reference_validator.model import Box, Model, Tetrahedron, point
from devtools.reference_validator.verify.geometry import contains, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd.core.probe_regions import cross, dot, sub


def test_two_gate_reports_and_checked_crossing_have_different_scopes():
    report = json.loads(gates.ORIGINAL.with_name('matched_passage.json').read_bytes())
    assert json.loads(json.dumps(gates.run())) == report
    assert len(report['alphaspace2_original']) == 2
    small, large = report['profiles']
    assert (small['probe_A'], small['passage'], small['detour_certified']) == (
        1.0,
        'connected',
        True,
    )
    assert (
        large['probe_A'],
        large['passage'],
        large['reference']['hull']['gates_connected'],
    ) == (1.4, 'separate', False)
    for row in (small, large):
        assert set(row['matched']) == {'A', 'C'}
        assert len(row['opencastp_original']) == 2


def _input(tmp_path, case):
    archive, digest, selection, count = CASES[case]
    location = STUDIES.parent / 'molecular' / case
    report = json.loads((location / 'mouth_pilot.json').read_bytes())
    assert report['comparator_revision'] == 'a5422a58f834b75d61711a02c2b76d03c849e967'
    path = tmp_path / f'{case}.pdb'
    with (
        files('topomt.data').joinpath(archive, f'{case}.zip').open('rb') as stream,
        ZipFile(stream) as saved,
    ):
        path.write_bytes(saved.read(path.name))
    assert sha256(path.read_bytes()).hexdigest() == digest == report['pdb_sha256']
    ms = msm.convert(str(path), to_form='molsysmt.MolSys', structure_indices=0)
    ids = msm.select(ms, selection=selection)
    xyz = puw.get_value(msm.get(ms, selection=ids, coordinates=True), to_unit='nm')[0]
    radii = puw.get_value(
        msm.physchem.get_atomic_radius(
            ms, selection=ids, element='atom', definition='vdw'
        ),
        to_unit='nm',
    )
    assert len(ids) == count == report['atoms']
    arrays = sha256()
    for values, dtype in [(ids, '<i8'), (xyz, '<f8'), (radii, '<f8')]:
        arrays.update(np.asarray(values, dtype=dtype).tobytes())
    assert arrays.hexdigest() == report['input_arrays_sha256']
    model = Model.from_spheres(
        xyz.tolist(),
        radii.tolist(),
        report['probe_nm'],
        domain=Box(point(xyz.min(axis=0).tolist()), point(xyz.max(axis=0).tolist())),
    )
    (comparison,) = report['external_comparison']
    return (
        comparison,
        model,
        {int(i): a.center for i, a in zip(ids, model.atoms, strict=True)},
    )


def _read(p):
    return point(list(map(F, p)))


def _side(p, a, b, c):
    return dot(sub(p, a), cross(sub(b, a), sub(c, a)))


def test_crambin_registers_the_free_witness_in_a_common_carrier(tmp_path):
    control, model, centers = _input(tmp_path, '1crn')
    (match,) = control['registered_witnesses']
    p = _read(match['location']['anchor_nm'])
    assert match['carrier'] == [93, 192, 227, 232]
    assert match['location']['access'] == 'enclosed' and not control['dfnd_openings']
    assert contains(Tetrahedron(tuple(centers[i] for i in match['carrier'])), p)
    assert segment_is_free(model, p, p)


def test_two_lysozyme_mouths_have_an_interior_detour_and_common_hull_exit(tmp_path):
    comparison, model, centers = _input(tmp_path, '2lyz')
    assert comparison['support_count'] == 14
    assert comparison['shared_carriers_by_component'] == {'8': 6}
    assert list(comparison['dfnd_openings']) == ['15']
    mouths = comparison['opencastp_mouths']
    assert [len(m['triangles']) for m in mouths] == [2, 1]
    path = comparison['mouth_witness_passage']
    for mouth, anchor in zip(mouths, path['anchors_nm'], strict=True):
        assert mouth['triangles'][0]['locations'][0]['anchor_nm'] == anchor
        for triangle in mouth['triangles']:
            (loc,) = triangle['locations']
            p = _read(loc['anchor_nm'])
            assert loc['component_id'] == 8 and loc['access'] == 'open'
            assert (
                triangle_distance2(p, *(centers[i] for i in triangle['source_atoms']))
                == 0
            )
            assert segment_is_free(model, p, p)
    first, last = map(_read, path['anchors_nm'])
    assert not segment_is_free(model, first, last)
    detour = list(map(_read, path['interior_detour_nm']))
    assert len(detour) == 6 and (detour[0], detour[-1]) == (first, last)
    shared = path['common_hull_patch']
    assert shared['id'] == 15
    paths = [list(map(_read, r['checked_polyline_nm'])) for r in shared['paths']]
    target = paths[0][-1]
    assert [r[0] for r in paths] == [first, last] and paths[1][-1] == target
    # The selected patch witness can belong to more than one triangle.
    incident = []
    for ids in comparison['dfnd_openings']['15']:
        face = tuple(centers[i] for i in ids)
        if triangle_distance2(target, *face) == 0:
            incident.append(set(ids))
            sides = [_side(p, *face) for p in centers.values()]
            assert min(sides) == 0 or max(sides) == 0
    assert len(incident) == 2 and set.intersection(*incident) == {368, 556}

    # Only propose small containing tetrahedra with SciPy. Strict containment
    # in the hull follows from the exact checks against four source atoms.
    coords = np.asarray(list(centers.values()), dtype=float)
    extreme = ConvexHull(coords).vertices
    mesh = Delaunay(coords[extreme])
    for route in [detour, *paths]:
        assert all(segment_is_free(model, x, y) for x, y in pairwise(route))
        for p in route:
            if p == target and route is not detour:
                continue
            i = int(mesh.find_simplex(np.asarray(p, dtype=float)))
            assert i >= 0
            tet = tuple(model.atoms[j].center for j in extreme[mesh.simplices[i]])
            assert contains(Tetrahedron(tet), p)
            assert all(_side(p, *f) for f in combinations(tet, 3))
