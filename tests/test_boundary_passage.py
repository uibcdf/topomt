"""Cross named sides without using the exterior, family or number of mouths."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product

import pytest

import topomt as tpm
from devtools.benchlab import simple_cubic_lattice as lattice
from devtools.benchlab.boundary_passage import boundary_passage
from devtools.benchlab.catalog_topology import run
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.geometry import segment_is_free
from docs.content.benchlab.synthetic.separated_gates import study as gates
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize(
    'step,regions,openings',
    [(1, 1, 1), (2, 1, 24), (3, 1, 24), (4, 8, 0), (5, 0, 0)],
)
def test_finite_lattice_against_analytic_passages_and_checked_partitions(
    step, regions, openings, backend
):
    model = lattice.model_at(step)
    assert model.probe == step / 16
    assert [a.center for a in model.atoms] == list(product((-0.5, 0, 0.5), repeat=3))
    assert all(a.radius == 0.125 for a in model.atoms)
    row = lattice.observe(step, backend=backend)
    assert row['reference']['reference_regions'] == regions
    assert row['reference']['reference_openings'] == openings
    assert len(row['parents']) == regions
    assert sum(len(parent['opening_ids']) for parent in row['parents']) == openings
    assert row['public'] == (
        {'percolating': 1} if openings else {'void': 8} if regions else {}
    )
    # The exact number of dry cells depends on the cube triangulation.
    if not regions:
        assert row['dry_cell_ids']
    if openings:
        (parent,) = row['parents']
        assert parent['wall_faces'] == 0 and not parent['mouths']
    assert set(row['axes']) == set('xyz')
    for crossing in row['axes'].values():
        assert crossing['clear_lines'] == (4 if openings else 0)
        assert crossing['status'] == ('connected' if openings else 'empty_side')
        assert crossing['component_ids'] == ([1] if openings else [])
        ends = [{r['opening_id'] for r in side} for side in crossing['sides']]
        assert len(ends) == 2
        if openings == 1:
            assert ends == [{1}, {1}]
        elif openings:
            assert all(len(side) == 4 for side in ends)
            assert ends[0].isdisjoint(ends[1])
        else:
            assert ends == [set(), set()]


@pytest.mark.parametrize('step,half_width', [(1, None), (2, 0), (3, F(3, 16))])
def test_lateral_escape_at_and_beside_the_central_grid_plane(step, half_width):
    model = lattice.model_at(step)
    # The worst covered point on each cell edge is its midpoint. The
    # straight line from the square center reaches it at the same bound.
    radius = model.atoms[0].radius + model.probe
    b = F(1, 4)
    if half_width is None:
        assert radius < b
    else:
        assert radius**2 == b**2 + half_width**2
    for j in (0, 1, 2, 47, 48, 49, 64):
        for sign in (-1, 1):
            x = F(sign * j, 256)
            expected = half_width is None or abs(x) > half_width
            for target in (point([x, 0, b]), point([x, 2 * b, b])):
                assert segment_is_free(model, point([x, b, b]), target) == expected


def test_archive_retains_the_owners_and_replayable_input():
    raw = (lattice.CASE / 'results_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == 'd375fdda50ab6ecf1eef40eb3882ee4cf6999c83bce84b48347cf63dd8ac5083'
    )
    saved = json.loads(gzip.decompress(raw))
    assert saved['input_sha256'] == lattice.INPUT
    assert len(saved['profiles']) == 5
    for step, row in enumerate(saved['profiles'], start=1):
        assert row['model'] == lattice.model_at(step).digest
        assert row['probe_nm'] == step / 16
        owners = {p['component_id']: p for p in row['parents']}
        assert len(owners) == [1, 1, 1, 8, 0][step - 1]
        assert (
            sum(len(p['opening_ids']) for p in owners.values())
            == [1, 24, 24, 0, 0][step - 1]
        )
        assert set(row['axes']) == set('xyz')
        assert 'component_analysis' in {
            r['context']['method'] for r in row['scientific_attribution']['references']
        }
        for crossing in row['axes'].values():
            assert crossing['result_key'] == row['result_key']
            assert crossing['status'] == ('connected' if step <= 3 else 'empty_side')
            for side in crossing['sides']:
                for p in side:
                    assert p['opening_id'] in owners[p['component_id']]['opening_ids']


def test_lattice_reader_reconstructs_every_crossing_from_the_two_sides(monkeypatch):
    monkeypatch.chdir(lattice.CASE)
    notebook = json.loads((lattice.CASE / 'dfnd.ipynb').read_text())
    scope: dict = {}
    for cell in notebook['cells']:
        if cell['cell_type'] == 'code':
            exec(''.join(cell['source']), scope)
    assert scope['through_axes'] == ['xyz', 'xyz', 'xyz', '', '']


@pytest.mark.parametrize('radius,expected', [(1.0, 'connected'), (1.4, 'separate')])
def test_separated_gates_cannot_connect_via_ocean(radius, expected):
    topo = tpm.get_topography(
        str(gates.PDB),
        method='dfnd',
        probe_radius=puw.quantity(radius, 'angstroms'),
        connectivity_policy='shared_faces',
        backend='python',
        workers=1,
    )
    patches = topo.dfnd.dfn.region_graph['patches']
    sides = [
        [p['id'] for p in patches if p['on_hull'] and set(p['atom_indices']) <= atoms]
        for atoms in ({0, 1, 2, 3}, {0, 1, 4, 5})
    ]
    result = boundary_passage(topo.dfnd, *sides)
    assert result['status'] == expected
    assert all(result['sides'])
    assert (
        bool(result['component_ids'])
        == gates.reference(radius)['hull']['gates_connected']
    )
    reverse = boundary_passage(topo.dfnd, *reversed(sides))
    assert reverse['component_ids'] == result['component_ids']
    assert reverse['sides'] == result['sides'][::-1]
    if expected == 'separate':
        # Each of these hull triangles has two disconnected free patches.
        # Across the pair there are two separate finite ways through.
        ends = [
            [
                p['id']
                for p in patches
                if p['on_hull'] and set(p['atom_indices']) == face
            ]
            for face in ({0, 2, 4}, {1, 2, 4})
        ]
        assert [len(s) for s in ends] == [2, 2]
        assert boundary_passage(topo.dfnd, *ends)['component_ids'] == [1, 2]
        one, other = ends[0]
        assert boundary_passage(topo.dfnd, [one], [other])['status'] == 'separate'


def test_tube_passage_preserves_owners_and_reuses_geometry(monkeypatch):
    ackredit = pytest.importorskip('ackredit')
    from topomt import _ackredit

    topo = run('thin_tube_r35', 1.4, backend='python')
    (parent,) = topo.get_features(by='type', value='channel')
    a, b = topo.get_feature_depth_profile(parent.feature_id)['openings'].values()
    before = topo.to_records()
    with ackredit.session('passage'):
        result = boundary_passage(topo.dfnd, a['patch_ids'], b['patch_ids'])
    assert result['status'] == 'connected'
    assert result['component_ids'] == [1]
    assert result['result_key'] == topo.dfnd.dfn.parameters['result_key']
    assert result['probe_radius_nm'] == pytest.approx(0.14)
    assert result['source_attribution'] == topo.dfnd.attribution
    assert {
        r['context']['method'] for r in result['scientific_attribution']['references']
    } == {'component_analysis'}
    assert topo.to_records() == before
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    missing = boundary_passage(topo.dfnd, a['patch_ids'], [])
    assert missing['status'] == 'empty_side' and not missing['component_ids']
    assert missing['scientific_attribution']['status'] == 'unavailable'


def test_only_disjoint_strict_hull_patches_are_endpoints():
    data = run('thin_tube_r35', 1.4, backend='python').dfnd
    graph = data.dfn.region_graph
    a, b = [o['patch_ids'] for o in graph['openings']]
    assert boundary_passage(data, iter(a), iter(b))['status'] == 'connected'
    inner = next(p['id'] for p in graph['patches'] if not p['on_hull'])
    with pytest.raises(ValueError, match='disjoint'):
        boundary_passage(data, a, [*b, a[0]])
    for invalid in (-1, True, 1.0, inner, len(graph['patches'])):
        with pytest.raises(ValueError, match='hull patch'):
            boundary_passage(data, a, [invalid])
    local = tpm.get_topography(
        str(gates.PDB), method='dfnd', connectivity_policy='local_capacity'
    )
    with pytest.raises(ValueError, match='shared_faces'):
        boundary_passage(local.dfnd, a, b)
    graph['openings'][0]['component_id'] = -1
    with pytest.raises(ValueError, match='ownership'):
        boundary_passage(data, a, b)
