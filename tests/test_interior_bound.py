"""Check triangle bounds and separating surfaces independently of the bend."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import interior_bound as cut
from devtools.benchlab.opening_points import _partition_maxima
from devtools.reference_validator.model import Tetrahedron, point


@pytest.mark.parametrize('c', [(0, 4, 0), (2, 1, 0), (2, 3, 1)])
def test_face_bound_covers_acute_right_and_obtuse(c):
    tri = list(map(point, [(0, 0, 0), (4, 0, 0), c]))
    upper = cut.corner_bound(tri)
    assert upper >= _partition_maxima(tri, set(tri))[0]
    if c[1] <= 1:
        assert upper == 4


def test_require_a_full_hull_cover_and_a_complete_separator():
    vertices = list(map(point, [(0, 0, 0), (4, 0, 0), (0, 4, 0), (0, 0, 4)]))
    domain = Tetrahedron(tuple(vertices))
    pts = [*vertices, point((0, 0, 2))]
    tetra = [(0, 1, 2, 4), (1, 2, 3, 4)]
    faces = cut.cover(domain, pts, tetra)
    assert len(faces) == 7
    left, right = [{(0, 1, 2)}, {(1, 2, 3)}]
    assert cut._cut(pts, faces, left, right) == {0}
    assert cut.separator(faces, left, right, {0}) == [(1, 2, 4)]
    for wrong in [set(), {1}, {0, 1}]:
        with pytest.raises(ValueError):
            cut.separator(faces, left, right, wrong)
    for bad in [tetra[:1], tetra * 2, [tetra[0], tetra[0]]]:
        with pytest.raises(ValueError):
            cut.cover(domain, pts, bad)
    assert cut.clears(pts[:1], pts[1], pts[2], F(8))
    assert not cut.clears(pts[:1], pts[1], pts[2], F(9))


def test_connector_needs_a_detour_or_must_abstain():
    sites = [point((0, 0, 0))]
    ends = [point((-2, 0, 0)), point((2, 0, 0))]
    vertices = {3: point((0, 2, 0))}
    assert cut._path(sites, vertices, {}, ends, F(2)) == [3]
    assert cut._path(sites, vertices, {}, ends, F(3)) is None
    assert cut._path(sites, vertices, {}, ends, F(0)) == []


DIGEST = '425444c32c2ecf4b07d52ddc56b60295b76c1a4064814fed8bb9e4b77e7b8c1c'


def test_cut_matches_every_segment_and_neighboring_probes():
    from dataclasses import replace
    from math import inf, nextafter, sqrt

    from devtools.reference_validator.verify.geometry import segment_is_free

    saved = cut.study._read(cut.study.tube.CASE / 'interior_bound_v1.json.gz', DIGEST)
    assert (
        saved['protocol_sha256'] == cut.PROTOCOL
        and saved['parent_sha256'] == cut.PARENT
    )
    source = cut.study._read(
        cut.study.tube.CASE / 'opening_points_v1.json.gz', cut.PARENT
    )['bend']
    model = cut.study.bend_model()
    assert model.digest == saved['model_sha256'] == source['model_sha256']
    assert saved['passage']['openings'] == [2, 3] and saved['passage']['component'] == 1
    pts = [a.center for a in model.atoms]
    faces = cut.cover(model.domain, pts, saved['cells'])
    left, right = cut._terminals_from_record(source['mouths'])
    assert cut._cut(pts, faces, left, right) == set(saved['side'])
    separating = cut.separator(faces, left, right, set(saved['side']))
    assert [list(f) for f in separating] == saved['faces']
    d2 = F(saved['upper']['d2_nm2'])
    assert max(cut.corner_bound([pts[i] for i in f]) for f in separating) == d2
    assert saved['critical'] == [[64, 66, 79]]
    assert saved['metrics']['atoms'] == saved['critical'][0]
    assert saved['metrics']['capacity_nm'] == saved['upper']['limit_nm']
    path = cut.study._path(saved['metrics'])
    assert path[::44] == cut.study._path(source['metrics'])[::16]
    assert len(saved['passage']['segments']) == len(path) - 1 == 44
    r = model.atoms[0].radius
    x = sqrt(float(d2)) - float(r)
    while (r + F(x)) ** 2 >= d2:
        x = nextafter(x, -inf)
    while (r + F(nextafter(x, inf))) ** 2 < d2:
        x = nextafter(x, inf)
    for probe, expected in [(x, True), (nextafter(x, inf), False)]:
        received = replace(model, probe=F(probe))
        assert (
            all(segment_is_free(received, a, b) for a, b in zip(path, path[1:]))
            is expected
        )


def test_independent_downloads_recheck_mesh_and_complete_route(tmp_path, monkeypatch):
    import json
    import shutil
    from typing import Any

    case = cut.study.tube.CASE
    for path in (
        case / 'opening_points_v1.json.gz',
        case / 'interior_bound_v1.json.gz',
        cut.study.catalog.PDBS[cut.study.CASE],
    ):
        shutil.copyfile(path, tmp_path / path.name)
    monkeypatch.chdir(tmp_path)
    nb = json.loads((case / 'inspect_openings.ipynb').read_text())
    scope: dict[str, Any] = {}
    for cell in nb['cells']:
        if cell['cell_type'] == 'code':
            assert cell['execution_count'] and cell['outputs']
            if 'plot' not in cell['metadata'].get('tags', []):
                exec(''.join(cell['source']), scope)
    assert len(scope['cut']) == 73 and scope['checks'] == 6336
    assert scope['winner']['critical'] == [[64, 66, 79]]
