"""Controls for the dry part of a single finite component's probe sweep."""

from fractions import Fraction as F

import pytest

from devtools.benchlab.swept_component import _component_volume, _disjoint, _dry_support
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify._interval import _exact
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
    volume,
)
from tests.test_component_shore_reach import _asymmetric, _query
from tests.test_dfnd_contact_controls import _PYRAMIDS


def _ring():
    h = F(15, 16)
    xyz = [(-h, 0, 0), (h, 0, 0), (0, 1, 0), (0, 0, 1), (0, -1, 0), (0, 0, -1)]
    return _query(xyz, [F(3, 8)] * 4 + [F(5, 8)] * 2, F(1, 2), (1, 0))


def test_the_probe_reaches_a_dry_cell_across_only_an_edge():
    model, data = _ring()
    (wet,) = data.raw['region_graph']['components']
    sources = [a.center for a in model.atoms]
    center = point((0, F(1, 8), F(1, 8)))
    assert point_is_free(model, center)
    assert contains(Tetrahedron(tuple(sources[:4])), center)
    dry = _dry_support(model, data)
    assert len(dry) == 3
    shores = {
        r['tetrahedron_id']
        for r in data.raw['dry_interfaces']
        if r['interface_kind'] == 'shore'
    }
    (other,) = set(dry) - shores
    assert set(dry[other].vertices) == {sources[i] for i in (0, 1, 4, 5)}
    # Convexity proves at least the inner third in each dimension.
    for x in dry[other].vertices:
        y = point([v / 3 for v in x])
        assert contains(dry[other], y) and _squared(y, center) < model.probe**2
    assert volume(dry[other]) / 27 == F(5, 432)
    record = _component_volume(
        model, data, wet['id'], source_depth=1, volume_depth=10, max_width_nm3=0
    )
    cells = record['by_dry_cell_nm3']
    assert cells.keys() == dry.keys()
    assert F(5, 432) <= cells[other].lower <= cells[other].upper < volume(dry[other])
    assert record['bounds'].lower > sum(cells[i].lower for i in shores)
    assert record['bounds'] == sum(cells.values(), _exact(0))
    assert record['status'] == 'unresolved'


def test_one_dry_carrier_with_two_shores_only_counts_once():
    model, data = _asymmetric()
    shores = [
        r['tetrahedron_id']
        for r in data.raw['dry_interfaces']
        if r['interface_kind'] == 'shore'
    ]
    assert len(shores) == 2 and shores[0] == shores[1]
    record = _component_volume(
        model, data, 1, source_depth=0, volume_depth=7, max_width_nm3=F(1, 3)
    )
    assert record['status'] == 'met'
    assert record['by_dry_cell_nm3'] == {shores[0]: record['bounds']}
    assert 0 < record['bounds'].lower <= record['bounds'].upper <= F(2, 3)
    with pytest.raises(ValueError, match='component ID'):
        _component_volume(model, data, 33, max_width_nm3=0)


def test_empty_dry_support_gives_exact_zero_with_valid_budgets():
    model, data = _query(
        [(0, 0, 0), (0, 1, 0), (1, 0, 0), (0, 0, 1)], [F(1, 8)] * 4, F(1, 8), (1, 1)
    )
    row = _component_volume(model, data, 1, max_width_nm3=0)
    assert row['status'] == 'met' and row['bounds'] == _exact(0)
    assert row['by_dry_cell_nm3'] == {}
    with pytest.raises(ValueError, match='depth'):
        _component_volume(model, data, 1, max_width_nm3=0, volume_depth=-1)


def _split():
    xyz = list(_PYRAMIDS)
    h = F(63, 64)
    xyz[0], xyz[2] = (-h, -h, 0), (h, h, 0)
    return _query(xyz, [F(1, 4)] * 3 + [F(3, 4), F(3, 2), F(3, 2)], F(5, 8), (2, 2))


def test_owners_of_split_carriers_receive_separate_totals():
    model, data = _split()
    a, b = data.raw['region_graph']['components']
    assert a['tetrahedron_ids'] == b['tetrahedron_ids']
    first, second = [
        _component_volume(
            model, data, parent['id'], source_depth=1, volume_depth=10, max_width_nm3=0
        )
        for parent in (a, b)
    ]
    assert first['component_id'] != second['component_id']
    assert first['by_dry_cell_nm3'].keys() == second['by_dry_cell_nm3'].keys()
    assert first['bounds'].lower > 0 and second['bounds'].lower > 0


def test_reject_duplicate_or_missing_support():
    model, data = _ring()
    (bank,) = data.dfn.components.dry
    bank.node_indices.append(bank.node_indices[0])
    with pytest.raises(ValueError, match='dry support'):
        _dry_support(model, data)
    bank.node_indices.pop()
    data.raw['region_graph']['cells'].pop()
    with pytest.raises(ValueError, match='mesh'):
        _dry_support(model, data)


def test_volume_checks_allow_common_boundaries_but_reject_overlap():
    left = tuple(map(point, [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]))
    assert _disjoint(left, (*left[1:], point((1, 1, 1))))
    assert not _disjoint(left, (*left[1:], point((F(1, 4),) * 3)))
