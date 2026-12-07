"""Strict radius cuts, spatial inclusion and boundary events."""

import json
from fractions import Fraction

import numpy as np
import pytest

import topomt as tpm
from devtools.benchlab import catalog_topology
from devtools.benchlab import probe_radius_tree as tree
from devtools.benchlab import two_chamber_tube as tube
from devtools.reference_validator.model import decode_point, decode_scalar
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('reverse', [False, True])
def test_five_node_chain_preserves_contacts_and_sibling_order(reverse):
    series = tree.five_node_control(reverse=reverse)
    levels = series['levels']
    assert [c['probe_radius_angstrom'] for c in levels] == [3, 2.5, 2, 1.5, 1, 0.8]
    for cut, counts in zip(
        levels, [(0, 0), (2, 0), (2, 0), (2, 2), (2, 2), (1, 2)], strict=True
    ):
        assert (len(cut['regions']), len(cut['openings'])) == counts
    for cut in levels[3:5]:
        assert {frozenset(r['members']) for r in cut['regions']} == {
            frozenset(('left', 'left_end')),
            frozenset(('right', 'right_end')),
        }
    assert set(levels[-1]['regions'][0]['members']) == {
        'left',
        'right',
        'throat',
        'left_end',
        'right_end',
    }
    admissions = series['intervals'][2]
    assert (
        len(admissions['openings']['first_seen_ids']) == 2
        and admissions['regions']['joins'] == []
    )
    join = series['intervals'][-1]
    assert join['larger_probe_angstrom'] == 1 and join['smaller_probe_angstrom'] == 0.8
    assert len(join['regions']['joins']) == 1
    assert join['openings']['first_seen_ids'] == join['openings']['joins'] == []
    assert len({link['smaller_id'] for link in join['openings']['links']}) == 2


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_two_chamber_tree_matches_every_reference_cut_and_both_event_brackets(backend):
    source = tube.read_input()
    ref = json.loads((tube.CASE / 'reference_v1.json').read_text())['profiles']
    result = tube.native_tree(backend=backend)
    assert result['scope'] == 'finite_regions_and_hull_openings_at_sampled_radii'
    for cut, expected in zip(result['levels'], ref, strict=True):
        assert cut['probe_radius_nm'] == expected['probe_radius_nm']
        assert (len(cut['regions']), len(cut['openings'])) == (
            expected['n_regions'],
            expected['n_openings'],
        )
        chamber_ids = {n: p['component_id'] for n, p in cut['anchors'].items()}
        assert (chamber_ids['left'] == chamber_ids['right']) is expected[
            'interior_path'
        ]
        assert set(chamber_ids.values()) == {r['id'] for r in cut['regions']}
        end_ids = set()
        for name, loc in cut['mouth_points'].items():
            assert loc['hull'] == 'boundary'
            assert loc['anchor_nm'] == [
                str(Fraction(v)) for v in source['mouth_points'][name]
            ]
            if expected['mouth_openings'][name]:
                owner = chamber_ids[name.removesuffix('_end')]
                assert loc['component_id'] == owner
                mouth = next(o for o in cut['openings'] if o['id'] == loc['opening_id'])
                assert mouth['component_id'] == owner
                assert set(mouth['patch_ids']).intersection(loc['patch_ids'])
                end_ids.add(mouth['id'])
            else:
                assert loc['access'] == 'excluded' and loc['opening_id'] is None
        assert len(end_ids) == expected['n_openings']
    first, middle, last = result['intervals']
    for interval in result['intervals']:
        assert interval['intermediate_topology'] == 'unmeasured'
        assert interval['larger_result_key'] != interval['smaller_result_key']
        for domain in ('regions', 'openings'):
            assert interval[domain]['complete']
            for link in interval[domain]['links']:
                assert link['receiving_region_ids']
                if domain == 'openings':
                    assert link['receiving_patch_ids']
    assert (
        len(first['openings']['first_seen_ids']) == 2 and not first['regions']['joins']
    )
    assert not middle['regions']['joins'] and not middle['openings']['first_seen_ids']
    assert len(last['regions']['joins']) == 1 and not last['openings']['first_seen_ids']
    assert not last['openings']['joins'] and len(last['openings']['links']) == 2
    assert last['larger_probe_nm'] < first['smaller_probe_nm']


def test_incomplete_membership_preserves_cuts_and_withholds_events(monkeypatch):
    original = tree.locate_anchor

    def missing(data, p, *, backend):
        result = original(data, p, backend=backend)
        if data.dfn.query.probe_radius == 0.215:
            result.update(
                access='unresolved',
                component_id=None,
                region_ids=[],
                patch_ids=[],
                openings=None,
                reason='missing incidence in test',
            )
        return result

    monkeypatch.setattr(tree, 'locate_anchor', missing)
    first = tube.native_data(0.220, backend='python')
    result = tree.probe_radius_tree(first, puw.quantity([0.215, 0.220], 'nm'))
    (interval,) = result['intervals']
    assert len(result['levels'][1]['regions']) == 1
    for domain in ('regions', 'openings'):
        events = interval[domain]
        assert (
            not events['complete']
            and events['first_seen_ids'] is None
            and events['joins'] is None
        )
        assert all(
            link['smaller_id'] is None and link['reason'] for link in events['links']
        )


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_regions_in_one_carrier_and_their_separate_boundary_components_join(backend):
    data = tpm.get_topography(
        str(tpm.systems['separated_gates']['separated_gates.pdb']),
        method='dfnd',
        probe_radius=puw.quantity(1.4, 'angstroms'),
        connectivity_policy='shared_faces',
        min_size=0,
        backend=backend,
    ).dfnd
    anchors = {
        name: puw.quantity([x, 0, 1.5], 'angstroms')
        for name, x in (('left', -4), ('right', 4))
    }
    result = tree.probe_radius_tree(
        data, puw.quantity([1.4, 1.0], 'angstroms'), anchors=anchors, backend=backend
    )
    high, low = result['levels']
    a, b = high['anchors'].values()
    assert (
        a['tetrahedron_ids'] == b['tetrahedron_ids'] and len(a['tetrahedron_ids']) == 1
    )
    assert a['component_id'] != b['component_id']
    interval = result['intervals'][0]
    for domain in ('regions', 'openings'):
        (join,) = interval[domain]['joins']
        assert set(join['larger_ids']) == {r['id'] for r in high[domain]}
        assert [join['smaller_id']] == [r['id'] for r in low[domain]]
        assert not interval[domain]['first_seen_ids']


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_connection_via_a_detour_is_present_in_the_tree(backend):
    case = 'asymmetric_dumbbell'
    profile, larger = catalog_topology.read_reference(case)['profiles']
    assert not all(profile['checked_paths']['center_axis']['segments_clear'])
    assert all(
        profile['checked_paths']['large_chamber to small_chamber']['segments_clear']
    )
    data = catalog_topology.run(case, 1.4, backend=backend).dfnd
    probes = [float(decode_scalar(p['probe_nm'])) for p in (profile, larger)]
    anchors = {
        n: puw.quantity(decode_point(profile['named_points'][n]['point']), 'nm')
        for n in ('large_chamber', 'small_chamber')
    }
    result = tree.probe_radius_tree(
        data, puw.quantity(probes, 'nm'), anchors=anchors, backend=backend
    )
    high, low = result['levels']
    assert len({p['component_id'] for p in high['anchors'].values()}) == 2
    assert len({p['component_id'] for p in low['anchors'].values()}) == 1
    assert len(result['intervals'][0]['regions']['joins']) == 1
    assert not high['openings'] and not low['openings']


def test_witness_support_and_attribution_remain_traceable_after_reprobe():
    ackredit = pytest.importorskip('ackredit')
    base = tube.native_data(0.22, backend='python')
    model = tube.reference_model(0.22)
    assert Fraction(base.dfn.query.probe_radius) == model.probe
    for atom, xyz, r, i in zip(
        model.atoms,
        base.mesh.atoms.coords,
        base.mesh.atoms.radii,
        base.mesh.atoms.index_map,
        strict=True,
    ):
        assert (tuple(map(Fraction, xyz)), Fraction(r), int(i)) == (
            atom.center,
            atom.radius,
            atom.source_id,
        )
    graph = base.dfn.region_graph
    with ackredit.session('probe-radius tree'):
        result = tree.probe_radius_tree(
            base,
            puw.quantity([0.22, 0.215], 'nm'),
            anchors={'left': puw.quantity([-0.3125, 0, 0], 'nm')},
            backend='python',
        )
    high = result['levels'][0]
    for cut in result['levels']:
        assert cut['scientific_attribution']['status'] == 'recorded'
        refs = tpm.get_attribution(cut['anchors']['left'])['references']
        assert any(
            r['target'].endswith('locate_anchor') and r['roles'] == ['reused_result']
            for r in refs
        )
    for region in high['regions']:
        node = graph['nodes'][region['witness_region_id']]
        assert region['witness_nm'] == node['witness_nm']
        assert len(region['witness_atom_indices']) == 4
        assert (
            region['region_ids']
            is not graph['components'][region['id'] - 1]['region_ids']
        )
    for mouth in high['openings']:
        patch = graph['patches'][mouth['witness_patch_id']]
        assert (
            mouth['witness_atom_indices'] == patch['atom_indices'] and patch['on_hull']
        )
        assert mouth['patch_ids'] is not graph['openings'][mouth['id'] - 1]['patch_ids']


def test_local_fit_interior_join_and_escape_have_different_limits():
    result = tube.native_tree(backend='python')
    fit = result['local_fit']['left']
    lower, upper = map(Fraction, (fit['lower_nm'], fit['upper_nm']))
    distance2 = Fraction(5, 16) ** 2 + 2 * Fraction(3, 8) ** 2
    radius = Fraction(5, 16)
    assert (lower + radius) ** 2 <= distance2 <= (upper + radius) ** 2
    assert upper - lower <= Fraction(1, 2**64)
    assert {v['atom_index'] for v in fit['candidates']} == {4, 5, 6, 7}
    for v in fit['candidates']:
        assert (
            Fraction(v['squared_distance_nm2']) == distance2
            and Fraction(v['atomic_radius_nm']) == radius
        )
    for kwargs, bounds in (
        ({'other_anchor': 'right'}, (0.215, 0.220)),
        ({'mouth_point': 'left_end'}, (0.278, 0.285)),
        ({'mouth_point': 'right_end'}, (0.215, 0.220)),
        ({}, (0.278, 0.285)),
    ):
        bracket = tree.access_bracket(result, 'left', **kwargs)
        assert bracket['status'] == 'bracketed'
        assert (
            bracket['largest_passing']['probe_radius_nm'],
            bracket['smallest_failing']['probe_radius_nm'],
        ) == bounds
        assert bracket['smallest_failing']['anchor_fit'] == 'free'
        assert bracket['unresolved_radii_nm'] == []
    with pytest.raises(ValueError, match='one target'):
        tree.access_bracket(
            result, 'left', other_anchor='right', mouth_point='left_end'
        )


def test_censored_and_missing_samples_do_not_invent_a_threshold():
    source = tube.read_input()
    base = tube.native_data(0.278, backend='python')
    result = tree.probe_radius_tree(
        base,
        puw.quantity([0.220, 0.278], 'nm'),
        anchors={
            k: puw.quantity(p, 'nm') for k, p in source['chamber_anchors'].items()
        },
        backend='python',
    )
    escape = tree.access_bracket(result, 'left')
    assert escape['status'] == 'lower_bound_only' and escape['smallest_failing'] is None
    join = tree.access_bracket(result, 'left', other_anchor='right')
    assert join['status'] == 'upper_bound_only' and join['largest_passing'] is None
    for cut in result['levels']:
        cut['anchors']['left'].update(access='unresolved', component_id=None)
    missing = tree.access_bracket(result, 'left', other_anchor='right')
    assert missing['status'] == 'unresolved' and missing['unresolved_radii_nm'] == [
        0.278,
        0.220,
    ]


def test_require_distinct_finite_radii_strict_geometry_and_boundary_mouths():
    base = tube.native_data(0.220, backend='python')
    for invalid in (
        [2, 1],
        puw.quantity([1, 2], 'ps'),
        puw.quantity([1], 'nm'),
        puw.quantity([1, 1], 'nm'),
        puw.quantity([np.nan, 1], 'nm'),
        puw.quantity([1, -1], 'nm'),
        puw.quantity([True, False], 'nm'),
    ):
        with pytest.raises(ValueError, match='[Rr]adi'):
            tree.probe_radius_tree(base, invalid)
    probes = puw.quantity([0.278, 0.220], 'nm')
    local = base.at_probe(probes[0], connectivity_policy='local_capacity')
    with pytest.raises(ValueError, match='shared_faces'):
        tree.probe_radius_tree(local, probes)
    with pytest.raises(ValueError, match='boundary'):
        tree.probe_radius_tree(
            base, probes, mouth_points={'end': puw.quantity([0, 0, 0], 'nm')}
        )
