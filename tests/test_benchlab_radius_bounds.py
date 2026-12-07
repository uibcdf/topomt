"""Atomic-radius uncertainty on fixed centers, anchors and hull targets."""

import json
from fractions import Fraction
from hashlib import sha256

import numpy as np
import pytest

import topomt as tpm
from devtools.benchlab.radius_bounds import bound_anchor_access
from devtools.reference_validator.model import Atom, Model, Tetrahedron
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from tests.test_benchlab_public_topography import ROOT, values
from topomt import pyunitwizard as puw
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery, available_dfnd_backends
from topomt.dfnd.data import DFNDData

INPUT = ROOT / 'regular_tetrahedron/artifacts/regular_tetrahedron_v1/input.json'
DIGEST = '8634f70afdaf21cb8388887f5f80ae73dc36ef4f043198a10b525a93ebde5ce3'


@pytest.fixture(scope='module')
def centers():
    assert sha256(INPUT.read_bytes()).hexdigest() == DIGEST
    fixture = json.loads(INPUT.read_text())
    return values(fixture['coordinates'], 'coordinates', 'nm')


def make_data(centers, radii, probe, *, ids=None, backend='python'):
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(centers, 'nm'), puw.quantity(radii, 'angstroms'), atom_indices=ids
    )
    query = DFNDQuery(
        probe_radius=puw.get_value(puw.quantity(probe, 'angstroms'), to_unit='nm'),
        connectivity_policy='shared_faces',
    )
    return DFNDData(network, network.get_topography(query=query, backend=backend))


def checked_origin(data):
    mesh = data.mesh.atoms
    atoms = tuple(
        Atom(int(i), tuple(map(Fraction, p)), Fraction(r))
        for i, p, r in zip(mesh.index_map, mesh.coords, mesh.radii, strict=True)
    )
    model = Model(
        atoms,
        Fraction(data.dfn.query.probe_radius),
        Tetrahedron(tuple(a.center for a in atoms)),
        DIGEST,
    )
    checked = CheckedTopology(model, topology_certificate(model))
    point = (Fraction(0),) * 3
    loc = checked.query_anchors(anchors={'origin': point}, pairs=[])['locations'][
        'origin'
    ]
    if loc['point_state'] != 'free':
        assert loc['point_state'] == 'blocked'
        return 'excluded'
    region = next(
        r for r in checked.result['regions'] if r['region_id'] == loc['region_id']
    )
    return 'open' if region['touches_domain_boundary'] else 'enclosed'


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize(
    'probe, expected, reach, states',
    [
        (1.30, 'robust_open', 'always', ('open', 'open')),
        (1.35, 'model_dependent', 'model_dependent', ('open', 'enclosed')),
        (1.40, 'robust_enclosed', 'never', ('enclosed', 'enclosed')),
        (1.54, 'model_dependent', 'never', ('enclosed', 'excluded')),
        (1.60, 'robust_excluded', 'never', ('excluded', 'excluded')),
    ],
)
def test_cartesian_radius_bounds_match_independent_topology(
    centers, backend, probe, expected, reach, states
):
    low = make_data(centers, [1.68] * 4, probe, backend=backend)
    # Local row order and resulting region/patch IDs have no cross-model meaning.
    order = [2, 0, 3, 1]
    high = make_data(centers[order], [1.72] * 4, probe, ids=order, backend=backend)
    result = bound_anchor_access(
        low, high, puw.quantity([0] * 3, 'nm'), facet_atoms=(2, 0, 1), backend=backend
    )
    assert (result['access'], result['target_reachability']) == (expected, reach)
    assert result['target'] == {'kind': 'hull_facet', 'atom_indices': [0, 1, 2]}
    assert result['varied_atom_indices'] == [0, 1, 2, 3]
    assert [b['atom_index'] for b in result['radius_bounds_nm']] == [0, 1, 2, 3]
    for record in result['radius_bounds_nm']:
        assert (record['lower_nm'], record['upper_nm']) == (
            low.mesh.atoms.radii[0],
            high.mesh.atoms.radii[0],
        )
    for endpoint, data, state in zip(
        result['endpoints'].values(), (low, high), states, strict=True
    ):
        assert endpoint['location']['access'] == state == checked_origin(data)
        # Distances squared from a vertex to the tetrahedron centroid and
        # to its face centroid, using the actual received binary64 centers.
        half = Fraction(centers[0, 0])
        expanded = Fraction(data.mesh.atoms.radii[0]) + Fraction(
            data.dfn.query.probe_radius
        )
        assert (expanded**2 < 3 * half**2) == (state != 'excluded')
        assert (expanded**2 < 8 * half**2 / 3) == (state == 'open')
        assert endpoint['location']['result_key'] == data.dfn.parameters['result_key']
        assert endpoint['location']['anchor_nm'] == ['0'] * 3
        assert len(endpoint['target_patch_ids']) == (1 if state == 'open' else 0)
        for pid in endpoint['target_patch_ids']:
            assert data.dfn.region_graph['patches'][pid]['atom_indices'] == [0, 1, 2]


def test_cannot_reach_one_facet_while_another_stays_open(centers):
    low = make_data(centers, [1.72, 1.72, 1.72, 1.0], 1.35)
    high = make_data(centers, [1.72, 1.72, 1.72, 1.1], 1.35)
    p = puw.quantity([0] * 3, 'nm')
    assert checked_origin(low) == checked_origin(high) == 'open'
    # Three equal balls already cover this equilateral face at its farthest
    # nearest-vertex point (the circumcenter), independent of the fourth atom.
    half = Fraction(centers[0, 0])
    assert (
        8 * half**2 / 3
        < (Fraction(low.mesh.atoms.radii[0]) + Fraction(low.dfn.query.probe_radius))
        ** 2
    )
    result = bound_anchor_access(low, high, p, facet_atoms=(0, 1, 2))
    assert (result['access'], result['target_reachability']) == ('robust_open', 'never')
    assert result['varied_atom_indices'] == [3]
    any_exit = bound_anchor_access(low, high, p)
    assert any_exit['target'] == {'kind': 'any_hull_opening'}
    assert any_exit['target_reachability'] == 'always'


def test_whole_coplanar_facet_survives_a_change_of_source_triple():
    coords = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [0.5, 0.5, 1]]
    data = make_data(coords, [0.1] * 5, 0.1)
    anchor = puw.quantity([0.5, 0.5, 0.1], 'nm')
    a = bound_anchor_access(data, data, anchor, facet_atoms=(0, 1, 2))
    b = bound_anchor_access(data, data, anchor, facet_atoms=(1, 2, 3))
    assert a == b and a['varied_atom_indices'] == []
    assert a['target']['atom_indices'] == [0, 1, 2, 3]
    assert len(a['endpoints']['smallest_atoms']['target_patch_ids']) == 2
    for bad in ((0, 0, 2), (0, 9, 2), (0, 3, 4), (0, 1, True)):
        with pytest.raises(ValueError, match='facet'):
            bound_anchor_access(data, data, anchor, facet_atoms=bad)


def test_one_binary_step_in_one_radius_changes_strict_contact():
    centers = puw.quantity([[0, 0, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2]], 'nm')
    query = DFNDQuery(probe_radius=0.25, connectivity_policy='shared_faces')

    def at_radius(first):
        network = DelaunayFlowNetwork.from_coordinates_and_radii(
            centers, puw.quantity([first, 0.25, 0.25, 0.25], 'nm')
        )
        return DFNDData(network, network.get_topography(query=query, backend='python'))

    low, high = at_radius(np.nextafter(0.25, 0)), at_radius(0.25)
    p = puw.quantity([0.5, 0, 0], 'nm')
    result = bound_anchor_access(low, high, p)
    assert result['access'] == result['target_reachability'] == 'model_dependent'
    small = result['endpoints']['smallest_atoms']['location']
    large = result['endpoints']['largest_atoms']['location']
    assert (small['hull'], small['fit'], small['access']) == (
        'boundary',
        'free',
        'open',
    )
    assert (large['hull'], large['fit'], large['access']) == (
        'boundary',
        'contact',
        'excluded',
    )


def test_each_endpoint_retains_the_attribution_of_its_own_anchor(centers):
    ackredit = pytest.importorskip('ackredit')
    low = make_data(centers, [1.68] * 4, 1.35)
    high = make_data(centers, [1.72] * 4, 1.35)
    with ackredit.session('bounded-atomic-radii'):
        result = bound_anchor_access(low, high, puw.quantity([0] * 3, 'nm'))
    for endpoint in result['endpoints'].values():
        saved = tpm.get_attribution(endpoint['location'])
        assert saved['status'] == 'recorded'
        assert any(
            r['target'].endswith('locate_anchor') and r['roles'] == ['reused_result']
            for r in saved['references']
        )


def test_incomparable_models_and_unresolved_evidence(centers, monkeypatch):
    low = make_data(centers, [1.68] * 4, 1.35)
    high = make_data(centers, [1.72] * 4, 1.35)
    p = puw.quantity([0] * 3, 'nm')
    with pytest.raises(ValueError, match='probe'):
        bound_anchor_access(low, make_data(centers, [1.72] * 4, 1.4), p)
    with pytest.raises(ValueError, match='radius'):
        bound_anchor_access(high, low, p)
    with pytest.raises(ValueError, match='centers'):
        bound_anchor_access(
            low, make_data(np.nextafter(centers, np.inf), [1.72] * 4, 1.35), p
        )
    with pytest.raises(ValueError, match='atom IDs'):
        bound_anchor_access(
            low, make_data(centers, [1.72] * 4, 1.35, ids=[0, 1, 2, 8]), p
        )
    local = low.at_probe(
        puw.quantity(1.35, 'angstroms'), connectivity_policy='local_capacity'
    )
    with pytest.raises(ValueError, match='shared_faces'):
        bound_anchor_access(local, high, p)
    outside = bound_anchor_access(low, high, puw.quantity([20] * 3, 'nm'))
    assert (outside['access'], outside['target_reachability']) == ('outside', 'outside')
    # A missing lower endpoint assignment cannot establish enclosure for the box.
    monkeypatch.setitem(low.dfn.region_graph['cells'][0], 'region_ids', [])
    incomplete = bound_anchor_access(low, high, p)
    assert (incomplete['access'], incomplete['target_reachability']) == (
        'unresolved',
        'unresolved',
    )
    assert incomplete['endpoints']['smallest_atoms']['target_patch_ids'] is None
