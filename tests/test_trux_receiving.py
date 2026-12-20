"""Guard mesh slot and table interpretation without requiring T-Rux installation."""

from types import SimpleNamespace

import numpy as np
import pytest

from devtools.benchlab.trux_receiving import (
    EDGE_SLOTS,
    FACE_SLOTS,
    check_tables,
    normalized,
)


def _table(records):
    table: dict[tuple, int] = {}
    ids = [
        table.setdefault(tuple(row), 1 + len(table))
        for row in records.reshape(-1, records.shape[-1])
    ]
    return SimpleNamespace(
        vertices=np.asarray(list(table), dtype=np.int32),
        ids=np.asarray(ids, dtype=np.int32).reshape(records.shape[:2]),
    )


def _pair():
    xyz = np.array([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, -2)])
    cells = np.array([(0, 1, 2, 3), (0, 2, 1, 4)])
    neighbors = np.array([(-1, -1, -1, 1), (-1, -1, -1, 0)])
    slots = np.array([(-1, -1, -1, 3), (-1, -1, -1, 3)])
    return xyz, SimpleNamespace(
        simplices=cells,
        neighbors=neighbors,
        neighbor_slots=slots,
        faces=_table(np.sort(cells[:, FACE_SLOTS], axis=2)),
        edges=_table(np.sort(cells, axis=1)[:, EDGE_SLOTS]),
    )


def test_normalization_maps_neighbor_rows_and_opposite_vertex_slots():
    _, mesh = _pair()
    cells, neighbors = normalized(mesh.simplices, mesh.neighbors)
    reversed_cells = mesh.simplices[::-1, [3, 0, 1, 2]]
    reversed_neighbors = mesh.neighbors[::-1, [3, 0, 1, 2]]
    reversed_neighbors[:, 0] = 1 - reversed_neighbors[:, 0]
    other_cells, other_neighbors = normalized(reversed_cells, reversed_neighbors)
    np.testing.assert_array_equal(other_cells, cells)
    np.testing.assert_array_equal(other_neighbors, neighbors)
    assert list(neighbors[:, -1]) == [1, 0]


def test_face_slots_and_sorted_edge_slots_are_validated_independently():
    xyz, mesh = _pair()
    check_tables(xyz, mesh)
    mesh.neighbor_slots[1, 3] = 2
    with pytest.raises(ValueError, match='Nonreciprocal'):
        check_tables(xyz, mesh)
    mesh.neighbor_slots[1, 3] = 3
    mesh.edges.ids[1, [1, 2]] = mesh.edges.ids[1, [2, 1]]
    with pytest.raises(ValueError, match='unique table'):
        check_tables(xyz, mesh)
