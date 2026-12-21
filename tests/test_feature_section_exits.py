"""Check finite section exits without treating failed rays as confinement."""

from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab import local_exit_reference as ref
from devtools.benchlab.local_exit_study import _opening_at, _receive
from devtools.benchlab.motif_qualification import _capture, _state
from devtools.benchlab.route_escape_study import inputs
from devtools.benchlab.simple_cubic_lattice import _side, model_at
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd._anchor import locate_anchor


def _read(topo, parent, positions, normal, **kwargs):
    sections = [(puw.quantity(list(p), 'nm'), normal) for p in positions]
    return topo.get_feature_section_exits(parent.feature_id, sections, **kwargs)


def _snapshot(topo):
    return (
        _state(topo, {'dry': [b.raw_record for b in topo.dfnd.dfn.components.dry]}),
        topo.to_records(),
    )


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case', [ref.TUBE, ref.GROOVE])
def test_public_section_exits_match_the_tube_and_groove(case, backend):
    original = ref.model_for(case, 1.4)
    topo, _, model = _receive(case, 1.4, backend, original)
    before = _snapshot(topo)
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    tube = case == ref.TUBE
    path = ref.tube_path(model) if tube else []
    positions = ref.station_positions(case, path)
    rows = _read(
        topo, parent, positions, (0, 0, 1) if tube else (1, 0, 0), backend=backend
    )
    for p, row in zip(positions, rows['stations'], strict=True):
        assert len(row['rays']) == 4
        assert row['status'] == ('unresolved' if tube else 'exit_witnessed')
        free = [r for r in row['rays'] if r['status'] == 'clear']
        assert len(free) == (0 if tube else 1)
        for ray in free:
            end = tuple(map(F, ray['hull_point_nm']))
            assert end[2] > p[2] and segment_is_free(model, p, end)
            assert ray['terminal_role'] is None
            assert len(ray['opening_ids']) == 1
    assert _snapshot(topo) == before


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_crossing_resolves_physical_openings_and_the_selected_terminals(backend):
    model, tips, _ = inputs('four_arm_crossing')
    topo, _, (parent,), _ = _capture(model, backend)
    view = topo.get_feature_depth_profile(parent.feature_id)
    named = {}
    for name, tip in tips.items():
        hit = locate_anchor(topo.dfnd, puw.quantity(list(tip), 'nm'), backend=backend)
        named[name] = _opening_at(hit)
    for terminals, normal, other in (
        (('west', 'east'), (1, 0, 0), ('north', 'south')),
        (('south', 'north'), (0, 1, 0), ('east', 'west')),
    ):
        sides = tuple(view['openings'][named[t]]['patch_ids'] for t in terminals)
        result = _read(
            topo, parent, [(0, 0, 0)], normal, terminal_sides=sides, backend=backend
        )
        assert result['terminal_passage'] == 'connected'
        exits = [r for r in result['stations'][0]['rays'] if r['status'] == 'clear']
        assert {tuple(r['opening_ids']) for r in exits} == {(named[n],) for n in other}
        assert {r['terminal_role'] for r in exits} == {'other'}
        assert all(result['openings'][r['opening_ids'][0]]['mouth_id'] for r in exits)


def test_section_exits_requires_strict_capture_and_valid_arguments():
    topo = tpm.Topography()
    feature = topo.add_new_feature('channel')
    p = puw.quantity([0, 0, 0], 'nm')
    with pytest.raises(ValueError, match='shared_faces'):
        topo.get_feature_section_exits(feature, [(p, (1, 0, 0))])
    for sections in ([], [(p, (0, 0, 0))], [([0, 0, 0], (1, 0, 0))]):
        with pytest.raises(ArgumentError, match='sections'):
            topo.get_feature_section_exits(feature, sections)
    with pytest.raises(ArgumentError, match='terminal_sides'):
        topo.get_feature_section_exits(
            feature, [(p, (1, 0, 0))], terminal_sides=([1], [1])
        )


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('probe_step', [1, 2])
def test_open_hull_edge_keeps_both_roles_and_exact_tangent_blocks(probe_step, backend):
    model = model_at(probe_step)
    topo, _, (parent,), _ = _capture(model, backend)
    graph = topo.dfnd.dfn.region_graph
    sides = tuple(_side(graph, model, axis, F(1, 2)) for axis in (0, 2))
    position = (F(1, 4),) * 3
    outside = (F(1),) * 3
    result = _read(
        topo,
        parent,
        [position, outside],
        (1, 0, -1),
        terminal_sides=sides,
        backend=backend,
    )
    central, invalid = result['stations']
    diagonal = next(ray for ray in central['rays'] if ray['direction'] == [1, 0, 1])
    assert diagonal['hull_point_nm'] == ['1/2', '1/4', '1/2']
    assert invalid['status'] == 'unavailable' and invalid['rays'] == []
    if probe_step == 1:
        assert diagonal['status'] == 'clear'
        assert diagonal['terminal_role'] == 'ambiguous'
        assert len(diagonal['opening_ids']) == 1
        assert all(set(side).intersection(diagonal['patch_ids']) for side in sides)
    else:
        assert diagonal['status'] == 'blocked'
        assert diagonal['patch_ids'] == []


def test_section_query_credits_the_analysis_from_original_capture():
    ackredit = pytest.importorskip('ackredit')
    topo, _, (parent,), _ = _capture(model_at(1), 'python')
    with ackredit.session('section exits'):
        result = _read(topo, parent, [(F(1, 4),) * 3], (1, 0, 0))
    assert result['source_attribution'] == topo.dfnd.attribution
    credit = result['scientific_attribution']
    assert credit['status'] == 'recorded'
    assert 'component_analysis' in {
        row['context']['method'] for row in credit['references']
    }
