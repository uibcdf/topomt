"""Test full-precision shell ownership and empty public results."""

import gzip
import json

import pytest

import topomt as tpm
from devtools.benchlab import wet_shell_baseline as shells
from devtools.benchlab.wet_feature_baseline import ARCHIVE as FIVE
from devtools.benchlab.wet_feature_baseline import _check_model, _native
from devtools.benchlab.wet_readback import transfer_errors
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


@pytest.fixture(scope='module')
def saved():
    return json.loads(gzip.decompress(shells.ARCHIVE.read_bytes()))


@pytest.mark.parametrize('case', ['closed_shell', 'shell_with_opening'])
def test_checked_shell_uses_the_actual_parent_selection(saved, case):
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        system, ids, checked = shells.prepare(case)
        expected = saved[case]
        assert ids == list(range(0 if case == 'closed_shell' else 6, 72))
        assert checked.result['n_components'] == 1
        assert checked.result['n_boundary_patches'] == int(case == 'shell_with_opening')
        for backend in available_dfnd_backends():
            row, _ = shells.observe(case, system, ids, checked, backend)
            assert row == expected
            assert not row['errors']
            assert row['reference']['atoms']['source_ids'] == ids
            assert all(set(f['atoms']) <= set(ids) for f in row['public'])


def test_empty_registry_does_not_prove_exclusion(saved):
    dry = json.loads(FIVE.read_bytes())['profiles'][2]
    closed = saved['closed_shell']
    opened = saved['shell_with_opening']
    filtered = opened['filtered']
    (void,) = closed['public']
    assert void['type'] == 'void' and void['max_depth_hops'] is None
    (pocket,) = [f for f in opened['public'] if f['type'] == 'pocket']
    assert len(pocket['region_ids']) == 22
    assert pocket['max_depth_hops'] == 8 and len(pocket['children']) == 1
    assert filtered['public'] == dry['public'] == []
    assert not dry['native']['components']
    assert filtered['min_size'] == 1000
    assert filtered['native']['result_key'] == opened['native']['result_key']
    assert filtered['native']['components'] == opened['native']['components']
    assert filtered['witnesses'] == opened['witnesses']
    assert filtered['native']['suppressed'] == [pocket['source_id']]
    assert not transfer_errors([], filtered['native'])
    assert transfer_errors([], opened['native'])
    assert transfer_errors(opened['public'], filtered['native'])


def test_size_filter_keeps_the_exact_limit_and_preserves_each_carrier():
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        system, ids, model = shells.receive('shell_with_opening')

        def query(limit):
            return tpm.get_topography(
                system,
                method='dfnd',
                selection=ids,
                probe_radius=puw.quantity(1.4, 'angstroms'),
                connectivity_policy='shared_faces',
                dry_adjacency='positive_area',
                backend='python',
                workers=1,
                min_size=limit,
            )

        visible = query(22)
        hidden = query(23)
        (pocket,) = visible.get_features(by='type', value='pocket')
        depth = visible.get_feature_depth_profile(pocket.feature_id)
        carriers = {
            rid: part['tetrahedron_id'] for rid, part in depth['regions'].items()
        }
        assert len(set(carriers.values())) == 22
        assert len(visible.children_of(pocket.feature_id)) == 1
        assert hidden.to_records() == []
        for topo, cutoff in ((visible, 22), (hidden, 23)):
            data = getattr(topo, 'dfnd')
            _check_model(data, model, selection=tuple(ids), min_size=cutoff)
            assert carriers == {
                n['id']: n['tetrahedron_id'] for n in data.dfn.region_graph['nodes']
            }
            assert _native(data)['suppressed'] == (
                [] if cutoff == 22 else [pocket.source_id]
            )
        with pytest.raises(ValueError, match='policy'):
            _check_model(
                getattr(hidden, 'dfnd'), model, selection=tuple(ids), min_size=22
            )


@pytest.mark.parametrize('wrong', [['unknown'], ['duplicate', 'duplicate']])
def test_suppression_needs_a_unique_native_owner(saved, wrong):
    native = saved['shell_with_opening']['filtered']['native']
    bad_keys = [native['suppressed'][0] if k == 'duplicate' else k for k in wrong]
    assert transfer_errors([], dict(native, suppressed=bad_keys))


def test_invalid_cell_hint_cannot_certify_a_shell():
    hint = shells.cell_hints('closed_shell')
    hint[0]['support'] = []
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        model = shells.receive('closed_shell')[2]
    with pytest.raises(ValueError, match='support budget'):
        shells.verify_hints(model, hint)
