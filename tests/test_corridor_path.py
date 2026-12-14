"""Strict whole-segment and ordered DFN passage controls."""

from copy import deepcopy
from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import corridor_path as route
from devtools.benchlab import throat_volumes as tube
from devtools.reference_validator.model import Atom, Box, Model, point


def _model():
    atoms = (Atom(4, point((0, 1, 0)), F(1, 2)), Atom(7, point((0, -2, 0)), F(3, 2)))
    return Model(atoms, F(1, 2), Box(point((-3,) * 3), point((3,) * 3)), '0' * 64)


def test_contact_inside_segment_and_unrounded_ties():
    line = [(-2, 0, 0), (1, 0, 0)]
    model = _model()
    row = route.measure(model, line)
    assert not row['clear'] and row['margin_nm'] == ['0', '0']
    assert row['atoms'] == [4, 7]
    assert row['limits'] == [dict(segment=0, t='2/3', atoms=[4, 7], arc_nm=['2', '2'])]
    tiny = F(1, 2**220)
    other = replace(model.atoms[1], radius=model.atoms[1].radius - tiny)
    changed = replace(model, atoms=(model.atoms[0], other), probe=model.probe - tiny)
    positive = route.measure(changed, line)
    assert positive['clear'] and positive['atoms'] == [4]
    assert F(positive['margin_nm'][0]) == tiny
    assert not route.measure(replace(model, probe=model.probe + tiny), line)['clear']


def test_distinct_bottlenecks_endpoints_and_tortuosity():
    model = replace(_model(), probe=F())
    line = [(-1, 0, 0), (0, 0, 0), (0, 0, 1), (0, 0, 0), (1, 0, 0)]
    row = route.measure(model, line)
    assert row['clear'] and row['length_nm'] == ['4', '4']
    assert row['tortuosity'] == ['2', '2']
    assert {s['arc_nm'][0] for s in row['limits']} == {'1', '3'}
    for path in (
        [],
        line[:1],
        [line[0]] + line,
        [*line, line[0]],
        [(0, 0, 0), (4, 0, 0)],
    ):
        with pytest.raises(ValueError):
            route.measure(model, path)


@pytest.mark.parametrize('sites', [16, 20])
def test_a_face_crossing_and_an_interior_throat_are_the_same_physical_route(sites):
    model = (tube.parent if sites == 16 else tube.ref).fixture('narrow_interval')
    data = tube.native_data(model, backend='python')
    ends = [(-0.75, 0, 0), (0.75, 0, 0)]
    row = route.trace(model, data, ends)
    assert row['metrics']['clear'] and row['metrics']['atoms'] == [4, 5, 6, 7]
    assert row['metrics']['limits'][0]['arc_nm'] == ['1/2'] * 2
    assert len(set(row['openings'])) == 2
    assert row['openings'] == route.trace(model, data, ends[::-1])['openings'][::-1]
    (inferred,) = route.opening_chords(model, data)
    assert inferred['status'] == 'accepted'
    assert sorted(inferred['points_nm']) == sorted(row['metrics']['points_nm'])
    trace = row['segments'][0]
    assert trace[0]['patches'] and trace[-1]['patches']
    bad = deepcopy(row['segments'])
    bad[0][1]['regions'] = []
    with pytest.raises(ValueError, match='sequence'):
        route.trace(model, data, ends, expected=bad)
    with pytest.raises(ValueError, match='model'):
        route.trace(replace(model, probe=F(1, 8)), data, ends)
    if sites == 20:
        assert any(not piece['patches'] and piece['regions'] == [7] for piece in trace)
    else:
        assert any(piece['t'] == ['1/3', '1/3'] and piece['patches'] for piece in trace)


def test_progress_is_reversible_and_refuses_coincident_terminals():
    adjacency = {0: {1}, 1: {0, 2, 3}, 2: {1}, 3: {1}}
    distance, progress = route.progress(adjacency, {0}, {2})
    assert distance == 2 and progress[1] == progress[3] == F(1, 2)
    assert route.progress(adjacency, {2}, {0}) == (
        2,
        {i: 1 - t for i, t in progress.items()},
    )
    assert route.progress(adjacency, {1, 2}, {1}) == (0, {})


def test_no_jump_between_unrelated_local_regions():
    graph = dict(patches=[dict(region_ids=[0]), dict(region_ids=[1])], seams=[])
    location = dict(region_ids=[0, 1], patch_ids=[0, 1])
    with pytest.raises(ValueError, match='Disconnected'):
        route._incidence(graph, location)
    seam = dict(patch_ids=[0, 1], region_ids=[0, 1])
    route._incidence(dict(graph, seams=[seam]), location)
    with pytest.raises(ValueError, match='ownership'):
        route._incidence(graph, dict(region_ids=[0], patch_ids=[0, 1]))
