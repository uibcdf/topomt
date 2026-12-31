from fractions import Fraction as F

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.lateral_reference import CASE
from devtools.benchlab.trench_internal_neck import mesh_planes, tilted_model
from devtools.reference_validator.model import point
from devtools.reference_validator.power_contracts import domain_planes
from topomt.dfnd.core.probe_regions import cross


def test_face_planes_are_exact_oriented_and_deduplicated():
    centers = [
        point(coords)
        for coords in ((1, 0, 0), (1, 1, 0), (1, 0, 1), (1, 1, 1), (3, 0, 0))
    ]
    faces = [(0, 1, 2), (2, 1, 0), (2, 1, 3), (0, 1, 4), (1, 2, 4)]
    normals = point((0, 0, 1))
    opening = [point((0, 0, 0)), point((0, 1, 0))]
    enclosed = [point((2, 0, 0)), point((2, 1, 1))]
    assert mesh_planes(centers, faces, opening, enclosed, normals) == {
        (point((1, 0, 0)), F(1)): 2
    }
    assert mesh_planes(centers, faces, enclosed, opening, normals) == {
        (point((-1, 0, 0)), F(-1)): 2
    }
    assert not mesh_planes(centers, faces, [centers[0]], enclosed, normals)


def test_tilted_hull_omits_the_internal_neck_direction():
    original, model = tilted_model()
    expected = point((-4, 3, 0))
    assert len(original.atoms) == len(model.atoms) == 233
    assert len(model.domain.vertices) == 8
    assert all(any(cross(expected, point(row[:3]))) for row in domain_planes(model))
    assert all(F(float(v)) == v for a in model.atoms for v in (*a.center, a.radius))


def test_mesh_support_recovers_the_withheld_neck_and_enclosure():
    data = _read(
        CASE / 'internal_neck_v1.json.gz',
        '43d908872a22152ea2ed98470168cc33a9e97199c6400a40b5e4722980598a3e',
    )
    assert data['status'] == 'compared'
    assert data['routes']['hull'] == {'status': 'unresolved_cut', 'candidates': []}
    near, closure = data['samples']
    assert near['enclosed_ids'] == []
    assert F(closure['probe_nm']) == F(5, 32)
    assert len(closure['open_ids']) == len(closure['enclosed_ids']) == 1
    mesh = data['routes']['mesh']
    assert mesh['status'] == 'measured'
    (section,) = mesh['candidates']
    assert section == mesh['selected']
    assert [section['normal'], section['offset_nm']] == data['reference_plane']
    assert section['supporting_triangles'] == 56
    assert F(section['area_nm2'][0]) > 0
    assert mesh['reference_plane_matches']
    assert mesh['reference_volumes_include_measurements']
    assert 0 < F(mesh['enclosed_nm3'][0]) < F(mesh['base_nm3'][0])
