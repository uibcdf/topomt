"""Guard the owner-specific binary64 diagnostic used by both DFND policies."""

import numpy as np
import pytest

from topomt.dfnd.core import clearance


def _scalar_flag(coordinates, radii, face, apex, epsilon):
    p0, p1, p2 = coordinates[list(set(face))]
    normal = np.cross(p1 - p0, p2 - p0)
    norm = np.linalg.norm(normal)
    if norm <= epsilon:
        return True
    return abs(float(np.dot(coordinates[apex] - p0, normal / norm))) <= (
        float(radii[apex]) + epsilon
    )


def test_shared_planes_keep_separate_apex_flags_in_mesh_order(monkeypatch):
    xyz = np.array(
        [(0, 0, 0), (3, 0, 0), (0, 4, 0), (0, 0, -1), (0, 0, 2)], dtype=float
    )
    radii = np.array([0.5, 0.5, 0.5, 1.0, 0.25])
    tetra = np.array([(2, 1, 0, 4), (3, 0, 2, 1)])
    flat_faces = np.array([sorted(set(row) - {apex}) for row in tetra for apex in row])
    faces, owners = np.unique(flat_faces, axis=0, return_inverse=True)
    expected = np.array(
        [
            _scalar_flag(xyz, radii, face, apex, 0.0)
            for face, apex in zip(flat_faces, tetra.flat)
        ]
    ).reshape(tetra.shape)
    assert bool(expected[1, 0]) and not bool(expected[0, 3])
    cross = np.cross
    sizes = []

    def count_normals(a, b):
        sizes.append(len(a))
        return cross(a, b)

    monkeypatch.setattr(clearance.np, 'cross', count_normals)
    actual = clearance._face_intrusion_flags(
        xyz, radii, 0.0, faces, owners.ravel(), tetra, batch_size=2
    )
    np.testing.assert_array_equal(actual, expected)
    assert sum(sizes) == len(faces) == 7 and max(sizes) <= 2


@pytest.mark.parametrize('batch_size', [0, -1])
def test_nonpositive_face_batch_is_rejected(batch_size):
    with pytest.raises(ValueError, match='positive'):
        clearance._face_intrusion_flags(
            np.eye(4, 3),
            np.ones(4),
            0.0,
            np.array([[0, 1, 2]]),
            np.array([0]),
            np.array([3]),
            batch_size=batch_size,
        )


@pytest.mark.parametrize('epsilon', [0.0, 1e-7])
def test_apex_contact_matches_scalar_at_adjacent_binary64_radii(epsilon):
    rng = np.random.default_rng(3012)
    # Nonconsecutive IDs exercise the original set iteration order of a face.
    face = np.array([2, 7, 16])
    for _ in range(18):
        xyz = rng.normal(size=(19, 3))
        p0, p1, p2 = xyz[list(set(face))]
        normal = np.cross(p1 - p0, p2 - p0)
        distance = abs(np.dot(xyz[18] - p0, normal / np.linalg.norm(normal)))
        critical = distance - epsilon
        radii = np.ones(19)
        for radius in (
            np.nextafter(critical, 0.0),
            critical,
            np.nextafter(critical, np.inf),
        ):
            radii[18] = radius
            actual = clearance._face_intrusion_flags(
                xyz, radii, epsilon, face[None], np.array([0]), np.array([18])
            )
            assert actual[0] == _scalar_flag(xyz, radii, face, 18, epsilon)


def test_normal_at_degeneracy_cutoff_and_collapsed_face():
    for height in (0.0, np.nextafter(0.5, 0.0), 0.5, np.nextafter(0.5, 1.0)):
        xyz = np.array([(0, 0, 0), (1, 0, 0), (0, height, 0), (0, 0, 4)], dtype=float)
        flags = clearance._face_intrusion_flags(
            xyz, np.ones(4), 0.5, np.array([[0, 1, 2]]), np.array([0]), np.array([3])
        )
        assert flags[0] == (height <= 0.5)


def test_oblique_normal_degeneracy_preserves_the_scalar_cutoff():
    face = np.array([2, 7, 16])
    rng = np.random.default_rng(125)
    for _ in range(12):
        xyz = rng.normal(size=(18, 3))
        p0, p1, p2 = xyz[list(set(face))]
        normal = np.cross(p1 - p0, p2 - p0)
        norm = np.linalg.norm(normal)
        xyz[17] = p0 + normal / norm * (16 * (1 + norm))
        for epsilon in (np.nextafter(norm, 0.0), norm, np.nextafter(norm, np.inf)):
            flags = clearance._face_intrusion_flags(
                xyz, np.ones(18), epsilon, face[None], np.array([0]), np.array([17])
            )
            assert flags[0] == (norm <= epsilon)


def test_frame_replay_checks_owner_flags_and_public_fields_independently_of_timing():
    from devtools.benchlab.frame_preparation import check_record

    expected = {
        'example': {
            'input_sha256': 'pdb',
            'substrate': {'flags_sha256': 'flags'},
            'queries': {'local_capacity/flag_only': {'public_sha256': 'features'}},
        }
    }
    result = dict(
        case='example',
        policy='local_capacity',
        intrusion_policy='flag_only',
        input_sha256='pdb',
        fingerprints={'flags_sha256': 'flags', 'public_sha256': 'features'},
        runs=[{'seconds': 999}],
    )
    check_record(result, expected)
    for field in result['fingerprints']:
        with pytest.raises(ValueError, match=field):
            check_record(
                dict(
                    result,
                    fingerprints=dict(result['fingerprints'], **{field: 'changed'}),
                ),
                expected,
            )
