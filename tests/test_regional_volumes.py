"""Whole tetrahedra cannot be used as node volumes after a split."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import buried_split_reference as tube
from devtools.benchlab import regional_volumes as study
from devtools.benchlab.probe_access_volumes import native_data
from devtools.reference_validator.model import Box, point


@pytest.fixture(scope='module')
def split():
    model = replace(tube.fixture('narrow_interval'), probe=F(0.21783011555671694))
    graph = native_data(model, backend='python').dfn.region_graph
    (cell,) = [c for c in graph['cells'] if len(c['region_ids']) > 1]
    return model, graph, cell


def test_clipped_tetrahedron_distributes_its_volume_to_each_side(split):
    model, graph, cell = split
    box = model.domain
    cut = point((-0.25, *box.upper[1:]))
    left = Box(box.lower, cut)
    right = Box(point((-0.25, *box.lower[1:])), box.upper)
    whole, parts = study.regional_volumes(model, graph)
    _, west = study.regional_volumes(model, graph, left)
    _, east = study.regional_volumes(model, graph, right)
    a, b = cell['region_ids']
    assert parts[a].lower > 0 and parts[b].lower > 0
    assert study.agree(parts[a], parts[b])
    assert sorted(west[i].lower > 0 for i in (a, b)) == [False, True]
    assert sorted(east[i].lower > 0 for i in (a, b)) == [False, True]
    assert all(study.agree(parts[i], west[i] + east[i]) for i in parts)
    assert study.agree(whole, sum(parts.values(), study._exact(0)))


def test_duplicate_region_witness_cannot_double_count_the_cell(split):
    from copy import deepcopy

    model, graph, cell = split
    wrong = deepcopy(graph)
    a, b = cell['region_ids']
    wrong['nodes'][a]['witness_nm'] = wrong['nodes'][b]['witness_nm']
    with pytest.raises(ValueError, match='witness'):
        study.regional_volumes(model, wrong)
