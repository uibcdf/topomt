"""Dry component membership, physical exclusion, and local passage controls."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import passage_banks as study
from devtools.benchlab.local_exit_reference import GROOVE, TUBE
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.shape_study import agree as agree_shape
from devtools.reference_validator.verify._interval import _Interval
from topomt.dfnd import available_dfnd_backends

ARCHIVES = {
    (TUBE, 1.2): 'f844d15f60c1783f9637facc0c04dddb42626e4133c48f3409219f9f17222649',
    (TUBE, 1.4): 'b1df29e423b9f7b3608af7ea72bc4a78792c6d02c125c2eb42691f399f729e6c',
    (GROOVE, 1.4): '46e1a61925d5529655ae93a8ef947eaa69fd774bbb3f5e432a3858f2fca47789',
    (GROOVE, 2.2): '9c28b52b2e669f67dae09c116a4ca8457a8160f330c533779205c093ca74cd4b',
}


def test_shared_face_edge_vertex_and_isolate():
    tets = [
        (0, 1, 2, 3),
        (0, 1, 2, 4),
        (3, 4, 5, 6),
        (1, 2, 7, 8),
        (8, 9, 10, 11),
        (12, 13, 14, 15),
    ]
    groups, face = study._partition(tets, 3)
    assert groups == [[0, 1], [2], [3], [4], [5]]
    assert face == [(0, 1)]
    groups, edge = study._partition(tets, 2)
    assert groups == [[0, 1, 3], [2], [4], [5]]
    assert edge == [(0, 1), (0, 3), (1, 3)]
    assert study._partition([], 3) == ([], [])
    with pytest.raises(ValueError, match='face or edge'):
        study._partition(tets, 1)
    with pytest.raises(ValueError, match='distinct'):
        study._partition(tets + [tets[0]], 2)


def test_policy_comparison_keeps_opening_support():
    graph: dict = dict(
        nodes=[{'id': 0}],
        components=[dict(component_key='A', region_ids=[0])],
        openings=[dict(external_link_key='X', patch_ids=[3])],
    )
    other: dict = dict(graph, openings=[dict(external_link_key='Y', patch_ids=[3])])
    assert study._geometry(graph) == study._geometry(other)
    other['openings'][0]['patch_ids'] = [4]
    assert study._geometry(graph) != study._geometry(other)
    assert graph['openings'][0]['external_link_key'] == 'X'


def _model(radius):
    from devtools.reference_validator.model import Atom, Box, Model, point

    positions = [point(v) for v in [(0, 0, 0), (2, 0, 0), (0, 2, 0)]]
    return Model(
        tuple(Atom(i, p, F(radius)) for i, p in enumerate(positions)),
        F(),
        Box(point((-4, -4, -4)), point((4, 4, 4))),
        '0' * 64,
    )


def test_wall_cover_distinguishes_a_hole_from_an_exhausted_budget():
    from devtools.benchlab import lateral_barrier as wall

    model = _model('1.5')
    triangle = tuple(a.center for a in model.atoms)
    assert wall._cover_triangle(model, triangle, {0, 1, 2}, 0)['state'] == 'unresolved'
    proof = wall._cover_triangle(model, triangle, {0, 1, 2}, 8)
    assert proof['state'] == 'covered' and len(proof['pieces']) > 1
    assert wall._cover_triangle(model, triangle, {0, 2}, 8)['state'] == 'gap'
    assert wall._cover_triangle(_model('0.9'), triangle, {0, 1, 2}, 8)['state'] == 'gap'


def test_chord_counts_tangent_atoms_and_all_ties():
    from devtools.benchlab import lateral_barrier as wall
    from devtools.reference_validator.model import point

    a, b = point((-2, 1, 0)), point((3, 1, 0))
    assert wall._blockers(_model(1), a, b) == [0, 1, 2]
    assert not wall._blockers(_model('0.99'), a, b)
    with pytest.raises(ValueError, match='hull'):
        wall._blockers(_model(1), point((-5, 1, 0)), b)


@pytest.mark.parametrize('crossed', [True, False])
def test_dry_seam_contact_requires_positive_area(crossed):
    from devtools.reference_validator.model import point

    coords = {
        i: point(p)
        for i, p in enumerate(
            [(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0), (1, 1, 1), (1, 1, -1)]
        )
    }
    upper = [(0, 1, 2, 4), (0, 2, 3, 4)]
    lower = [(0, 1, 3, 5), (1, 2, 3, 5)] if crossed else [(0, 1, 2, 5), (0, 2, 3, 5)]
    tets = upper + lower
    seams = study._seams(coords, tets, tets)
    assert len(seams) == (4 if crossed else 0)
    for overlap in seams:
        polygon = overlap['polygon_nm']
        assert len(polygon) == 3
        assert ['1', '1', '0'] in polygon
        # Each of the four intersections has area 1 nm².
        a, b, c = [list(map(F, p)) for p in polygon]
        assert abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) == 2
    assert not study._seams(coords, tets, upper)


def _compare(new, old):
    for row in (new, old):
        assert {'dfnd', 'geometry', 'numpy', 'component_analysis'} <= {
            ref['context']['method']
            for ref in row.pop('scientific_attribution')['references']
        }
    a, b = new['graph'], old['graph']
    pairs = [(a['obstacle'], b['obstacle'])]
    for policy in ('face', 'edge'):
        for name, bank in a['banks'][policy].items():
            pairs.append((bank, b['banks'][policy][name]))
    for x, y in pairs:
        # The interval bounds can depend on the numerical eigenvectors.
        agree_shape([x.pop('shape'), y.pop('shape')])
        for u, v in zip(x.pop('diameters'), y.pop('diameters'), strict=True):
            assert agree(_Interval(*map(F, u)), _Interval(*map(F, v)))
    assert new == old


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case, radius', ARCHIVES)
def test_dry_graph_and_passage(case, radius, backend):
    filename = f'passage_{case}_{round(10 * radius)}_v1.json.gz'
    saved = study._read(study.FOLDER / filename, ARCHIVES[case, radius])
    fresh = study.measure(case, radius, backend=backend)
    _compare(fresh, saved)
    g, p = fresh['graph'], fresh['passage']
    face, edge = g['banks']['face'], g['banks']['edge']
    assert len(g['coverage']) == len(g['tets'])
    assert len(edge) == len(g['area_groups']) == 1
    assert g['area_groups'] == [list(range(len(g['tets'])))]
    obstacle = g['obstacle']
    atoms = sorted({i for tet in g['tets'] for i in tet})
    assert obstacle['strict_groups'] == obstacle['closed_groups'] == [atoms]
    assert 0 < F(g['dry_nm3']) < F(obstacle['moments'][0][0])
    rays = [r for station in p['rays'] for r in station]
    assert len(rays) == 84 and len(p['chords']) == 21
    blocked = [(c['start'], c['end']) for c in p['chords'] if c['blockers']]
    hits = sum(r['kind'] == 'wall' for r in rays)
    if case == TUBE:
        assert len(face) == 1 and not g['seams']
        assert hits == 84
        assert set(p['sides']) == {'+x', '-x', '+y', '-y'}
        for side in p['sides'].values():
            assert side['all'] == side['dry_sources']
            assert len(side['all']) == 2
            assert all(t['state'] == 'covered' and t['pieces'] for t in side['all'])
        assert p['axis_blockers'] == ([36] if radius == 1.4 else [])
        assert len(blocked) == (6 if radius == 1.4 else 0)
        assert (0, 6) not in blocked
    else:
        assert hits == 49 and not blocked
        assert F(p['strip']['half_width_nm']) == (
            F('0.1') if radius == 1.4 else F('0.05')
        )
        assert len(face) == 9
        owners = {i: key for key, bank in face.items() for i in bank['nodes']}
        cross = {tuple(e) for e in g['extra_links'] if owners[e[0]] != owners[e[1]]}
        surfaces = {tuple(sorted(s['nodes'])) for s in g['seams']}
        assert len(cross) == (386 if radius == 1.4 else 393)
        assert len(surfaces.intersection(cross)) == 164
        assert (
            len({tuple(sorted((owners[i], owners[j]))) for i, j in cross & surfaces})
            == 12
        )


def test_opposite_dry_quarters_of_an_octahedron_only_share_an_edge():
    from devtools.reference_validator.model import point

    # Four tetrahedra around a common axis. Intervening quarters stay wet.
    coords = {
        10: point((0, 0, -1)),
        11: point((0, 0, 1)),
        12: point((1, 0, 0)),
        13: point((0, 1, 0)),
        14: point((-1, 0, 0)),
        15: point((0, -1, 0)),
    }
    mesh = [(10, 11, 12, 13), (10, 11, 13, 14), (10, 11, 14, 15), (10, 11, 12, 15)]
    dry = mesh[::2]
    assert study._partition(dry, 3) == ([[0], [1]], [])
    assert study._seams(coords, mesh, dry) == []
    assert study._partition(dry, 2) == ([[0, 1]], [(0, 1)])
