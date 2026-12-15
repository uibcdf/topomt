"""Audit winding on the native region and patch witnesses."""

import pytest

from devtools.benchlab import toroidal_dfn as native


def test_axis_exclusion_rejects_edge_vertex_and_interior_contact():
    assert native.misses_axis([(1, 0, 0), (1, 0, 1), (1, -1, 0), (1, 1, 0)])
    assert native.misses_axis([(1, 0, 0), (1, 0, 1), (0, 1, 0), (1, 2, 0)])
    for p in [(0, 0, 0), (-1, 0, 0), (-1, -1, 0)]:
        assert not native.misses_axis([(1, 0, 0), (1, 0, 1), (0, 1, 0), p])


def test_saved_geometry_matches_both_held_queries():
    record = native.geometry()
    assert record['selected']['projection']['crossings'] == 1
    assert len(record['clear_at_high']) == 9 and not any(record['clear_at_high'])
    assert record['selected']['d2_nm2'] == record['bound']['d2_nm2']


def test_unsupported_incidence_is_rejected():
    for key in ('seams', 'openings'):
        graph: dict[str, list[int]] = dict(seams=[], openings=[])
        graph[key].append(1)
        with pytest.raises(ValueError, match='enclosed'):
            native.search(None, graph)


def test_direct_dfn_search_and_physical_trace_share_one_enclosed_owner():
    from devtools.benchlab.asymmetric_chamber import _read

    saved = _read(
        native.circuit.CASE / 'circuit_dfn_v1.json.gz',
        'b8e5c7496e476588b11541022054869e2bb1368baf43a9c1d0f77325a8034f18',
    )
    assert (
        saved['protocol_sha256'] == native.PROTOCOL
        and saved['geometry_sha256'] == native.GEOMETRY
    )
    low, high = saved['profiles']
    first, second = low['search'], high['search']
    assert first['windings'] == [1] and second['windings'] == []
    assert not second['axis_regions'] and not second['unresolved']
    assert second['inventory']['rank'] == 7
    (owner,) = first['owners']
    assert owner not in first['axis_components']
    assert owner == low['mapping']['REG-22'] == low['passage']['component']
    assert not low['passage']['openings'] and low['feature'] == 'VOI-1'
    (loop,) = first['inventory']['loops']
    pairs = {(i, j) if i >= 0 else (j, i) for i, j in zip(loop, loop[1:])}
    assert len(pairs & set(map(tuple, first['blocked']))) == 5
    assert len(low['passage']['segments']) == 9
