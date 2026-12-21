"""Receive and validate one ordinary T-Rux triangulation for DFND."""

from fractions import Fraction

import numpy as np
from depdigest import dep_digest

from topomt._ackredit import operation
from topomt._private.smonitor import LibraryNotFoundError

from .core.probe_regions import cross, dot, sub

_FACE_SLOTS = np.array(((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)))
_EDGE_SLOTS = np.array(((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)))


def _indices(values, shape, lower, upper):
    return (
        isinstance(values, np.ndarray)
        and values.shape == shape
        and values.dtype.kind == 'i'
        and np.all(values >= lower)
        and np.all(values < upper)
    )


def _check_orientation(vertices):
    # Uncertain float determinants (including underflow and overflow) go to
    # the exact sign on the original coordinates, rather than a volume cutoff.
    with np.errstate(over='ignore', under='ignore', invalid='ignore'):
        a, b, c = (vertices[:, i] - vertices[:, 0] for i in (1, 2, 3))
        volume = np.einsum('ij,ij->i', a, np.cross(b, c))
        limits = np.max(np.abs(vertices), axis=1) * 2
        scale = np.maximum(limits, np.finfo(float).tiny)
        bound = (64 * np.finfo(float).eps * scale[:, 0]) * scale[:, 1] * scale[:, 2]
    valid = np.isfinite(volume) & (volume > np.maximum(bound, np.finfo(float).tiny))
    for points in vertices[~valid]:
        origin, *rest = [tuple(map(Fraction, p)) for p in points]
        u, v, w = [sub(p, origin) for p in rest]
        if dot(u, cross(v, w)) <= 0:
            raise ValueError('T-Rux returned a nonpositive simplex orientation')


def _check_table(table, expected, atom_count):
    if table is None:
        raise ValueError('T-Rux did not return the requested topology tables')
    vertices, ids = table.vertices, table.ids
    if not (
        isinstance(vertices, np.ndarray)
        and vertices.ndim == 2
        and len(vertices)
        and _indices(vertices, (len(vertices), expected.shape[-1]), 0, atom_count)
        and _indices(ids, expected.shape[:2], 1, len(vertices) + 1)
    ):
        raise ValueError('Invalid T-Rux unique table or IDs')
    slots = ids - 1
    first = np.full(len(vertices), slots.size, dtype=np.intp)
    np.minimum.at(first, slots.ravel(), np.arange(slots.size))
    ordered = vertices[np.lexsort(vertices.T[::-1])]
    if (
        first[-1] == slots.size
        or np.any(first[1:] <= first[:-1])
        or np.any(np.all(ordered[1:] == ordered[:-1], axis=1))
        or not np.array_equal(vertices[slots], expected)
    ):
        raise ValueError('Inconsistent T-Rux unique table or first-appearance order')
    return slots


def _check_topology(xyz, mesh):
    cells, peers, slots = mesh.simplices, mesh.neighbors, mesh.neighbor_slots
    n = len(xyz)
    if not isinstance(cells, np.ndarray) or cells.ndim != 2 or not len(cells):
        raise ValueError('T-Rux did not return a nonempty tetrahedral mesh')
    shape = (len(cells), 4)
    if not (
        _indices(cells, shape, 0, n)
        and _indices(peers, shape, -1, len(cells))
        and _indices(slots, shape, -1, 4)
    ):
        raise ValueError('Invalid T-Rux cell, neighbor or reciprocal indices')
    if not np.all(np.bincount(cells.ravel(), minlength=n)):
        raise ValueError('T-Rux omitted at least one input site')
    _check_orientation(xyz[cells])

    faces = np.sort(cells[:, _FACE_SLOTS], axis=2)
    face_slots = _check_table(mesh.faces, faces, n)
    _check_table(mesh.edges, np.sort(cells, axis=1)[:, _EDGE_SLOTS], n)
    source, side = np.nonzero(peers >= 0)
    target, reciprocal = peers[source, side], slots[source, side]
    counts = np.bincount(face_slots.ravel(), minlength=len(mesh.faces.vertices))
    if (
        not np.array_equal(peers < 0, slots < 0)
        or np.any(source == target)
        or not np.array_equal(peers[target, reciprocal], source)
        or not np.array_equal(slots[target, reciprocal], side)
        or not np.array_equal(face_slots[source, side], face_slots[target, reciprocal])
        or np.any(counts[face_slots] != np.where(peers < 0, 1, 2))
    ):
        raise ValueError('Nonreciprocal T-Rux mesh incidences')
    ordered = np.sort(cells, axis=1)
    ordered = ordered[np.lexsort(ordered.T[::-1])]
    if np.any(np.all(ordered[1:] == ordered[:-1], axis=1)):
        raise ValueError('T-Rux returned duplicate tetrahedra')


@dep_digest('trux')
def _load_trux():
    import trux

    return trux


def _receive_trux(xyz, source_ids, tie_policy):
    try:
        trx = _load_trux()
    except (ImportError, LibraryNotFoundError) as exc:
        raise ImportError(
            "DFND triangulation_provider='trux' requires an installed T-Rux "
            'with its native extension. SciPy is available through the default mesh config.'
        ) from exc

    info = trx.provider_info()
    identity = dict(
        provider=info.provider,
        version=info.version,
        native_sha256=info.native_sha256,
        tie_policy=tie_policy,
    )
    with operation('trux', route='original', identity=identity):
        try:
            points = np.require(xyz, dtype=np.float64, requirements=['C', 'A'])
            options = dict(profile='topology', execution='cpu', threads=1)
            if tie_policy == 'strict':
                mesh = trx.triangulate(points, **options)
            else:
                mesh = trx.triangulate_with_report(
                    points, tie_policy=tie_policy, **options
                ).mesh
        except (trx.GeometryError, trx.EngineError) as exc:
            ids = [
                int(source_ids[i]) for i in exc.site_indices if 0 <= i < len(source_ids)
            ]
            raise ValueError(
                f'T-Rux declined the DFND mesh ({exc.code}) at source atom IDs {ids}'
            ) from exc
        _check_topology(xyz, mesh)
    return mesh, identity
