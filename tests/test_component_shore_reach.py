"""Independent controls for body reach beyond the incident wet cell."""

from copy import deepcopy
from fractions import Fraction as F

import numpy as np
import pytest

from devtools.benchlab.component_shore_reach import _component_reach, _verified_regions
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
    segment_is_free,
)
from tests.test_dfnd_contact_controls import _FIVE, _PYRAMIDS, _UNIT, _check_hull
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery
from topomt.dfnd.data import DFNDData
from topomt.dfnd.graph import DelaunayFlowNetwork


def _query(xyz, radii, p, counts):
    model = _check_hull(xyz, radii, p, counts)
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(np.asarray(xyz, dtype=float), 'nm'),
        puw.quantity(np.asarray(radii, dtype=float), 'nm'),
    )
    query = DFNDQuery(
        probe_radius=float(p),
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
    )
    raw = network.get_topography(query=query, backend='python', workers=1)
    data = DFNDData(network, raw)
    graph = data.dfn.region_graph
    assert (len(graph['components']), len(graph['openings'])) == counts
    return model, data


def _asymmetric(p=F(1, 2)):
    xyz = [(-1, 0, 0), (0, 2, 0), (1, 0, 0), (0, -1, 0), (0, 0, 2), (0, 0, -2)]
    expanded = [F(3, 4)] * 3 + [F(7, 8), F(17, 8), F(3, 4)]
    return _query(xyz, [r - p for r in expanded], p, (1, 1))


def test_only_a_remote_cell_can_reach_the_upper_shore():
    model, data = _asymmetric()
    # A hand-constructed path and two interior points independent of the search.
    port = point((0, 1, 0))
    x = point((0, F(1, 8), -F(1, 4)))
    q = point((0, 0, F(1, 8)))
    y = point((0, -F(1, 16), F(1, 8)))
    assert segment_is_free(model, point((0, 1, F(1, 16))), port)
    assert segment_is_free(model, port, x)
    assert max(_squared(x, w) for w in (q, y)) < model.probe**2
    assert not point_is_free(model, q) and not point_is_free(model, y)
    interface = next(
        r for r in data.raw['dry_interfaces'] if r['atom_indices'] == [0, 2, 4]
    )
    (row,) = _component_reach(model, data, interface_id=interface['dry_interface_id'])
    assert row['local']['status'] == 'gap'
    assert row['remote']['status'] == row['status'] == 'reached'
    assert row['overlap'] is None
    placement = row['remote']
    node = data.dfn.region_graph['nodes'][placement['region_id']]
    assert node['component_id'] == row['component_id']
    assert node['tetrahedron_id'] != interface['neighbor_tetrahedron_id']
    cell = data.dfn.region_graph['cells'][node['tetrahedron_id']]
    source = Tetrahedron(tuple(model.atoms[i].center for i in cell['atom_indices']))
    center = placement['center_nm']
    assert contains(source, center) and point_is_free(model, center)
    assert center[2] < 0
    assert placement['beach_nm'][1] == 0 and placement['beach_nm'][2] > 0
    assert placement['past_beach_nm'][1] < 0 and placement['past_beach_nm'][2] > 0
    assert (
        max(_squared(center, placement[k]) for k in ('beach_nm', 'past_beach_nm'))
        < model.probe**2
    )


def test_smaller_body_misses_the_shore_with_the_same_admissible_centers():
    model, data = _asymmetric(F(1, 16))
    interface = next(
        r for r in data.raw['dry_interfaces'] if r['atom_indices'] == [0, 2, 4]
    )
    (row,) = _component_reach(model, data, interface_id=interface['dry_interface_id'])
    assert row['local']['status'] == row['remote']['status'] == row['status'] == 'gap'
    assert row['remote']['distance_lower_nm'] > model.probe
    assert row['overlap'] is None


def test_a_sealed_single_cell_has_no_remote_source():
    model, data = _query(_FIVE, [2 * _UNIT] * 5, 5 * _UNIT, (1, 0))
    (row,) = _component_reach(model, data)
    assert row['local']['status'] == row['status'] == 'reached'
    assert row['remote'] is row['overlap'] is None


def test_two_parents_share_carriers_without_sharing_regions():
    xyz = list(_PYRAMIDS)
    # Break the base diagonal tie while retaining two local regions per wet cell.
    h = F(63, 64)
    xyz[0], xyz[2] = (-h, -h, 0), (h, h, 0)
    radii = [F(1, 4)] * 3 + [F(3, 4), F(3, 2), F(3, 2)]
    model, data = _query(xyz, radii, F(5, 8), (2, 2))
    graph = data.dfn.region_graph
    a, b = graph['components']
    assert a['tetrahedron_ids'] == b['tetrahedron_ids']
    duplicate = deepcopy(graph)
    first, second = duplicate['components']
    second['id'] = first['id']
    for i in second['region_ids']:
        duplicate['nodes'][i]['component_id'] = first['id']
    with pytest.raises(ValueError, match='component ID'):
        _verified_regions(model, duplicate)
    rows = list(_component_reach(model, data))
    assert (
        len(rows)
        == len({(r['component_id'], r['dry_interface_id']) for r in rows})
        == 4
    )
    for row in rows:
        assert row['local']['status'] == row['remote']['status'] == 'reached'
        centers = []
        for key in ('local', 'remote'):
            pose = row[key]
            assert (
                graph['nodes'][pose['region_id']]['component_id'] == row['component_id']
            )
            centers.append(pose['center_nm'])
        assert centers[0][2] * centers[1][2] < 0
        assert (centers[0][0] + centers[0][1]) * (centers[1][0] + centers[1][1]) > 0
        for v in row['overlap'].values():
            assert all(_squared(c, v) < model.probe**2 for c in centers)


def test_a_parent_label_cannot_replace_a_checked_path():
    model, data = _asymmetric()
    graph = deepcopy(data.dfn.region_graph)
    port = next(p for p in graph['patches'] if len(p['region_ids']) == 2)
    port['witness_nm'] = ['0', '0', '2']
    with pytest.raises(ValueError, match='crossing'):
        _verified_regions(model, graph)
    graph = deepcopy(data.dfn.region_graph)
    graph['patches'] = []
    with pytest.raises(ValueError, match='connected'):
        _verified_regions(model, graph)
