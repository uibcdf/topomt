"""Check parallel crossings and original exits separately on one wet parent."""

from fractions import Fraction as F
from unittest.mock import patch

import pytest

from devtools.benchlab import pass_restriction_reference as ref
from devtools.benchlab import pass_restrictions as study
from devtools.benchlab import surface_wall_sweep as sweep
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from topomt.dfnd import region_graph


def test_saved_atom_keys_must_match_even_when_json_uses_strings():
    assert study.matches_saved(
        {'regions_by_atom': {5: [1], 6: [2]}}, {'regions_by_atom': {'5': [1], '6': [2]}}
    )
    assert not study.matches_saved(
        {'regions_by_atom': {5: [1], 6: [2]}}, {'regions_by_atom': {'5': [2], '6': [1]}}
    )


def _sample():
    layer = ref.read('symmetric')['layers'][1]
    exits = {name: [4] for name in layer['sectors']}
    links = dict(
        left=['low_left', 'high_left'],
        right=['low_right', 'high_right'],
        upper=['high_left', 'high_right'],
        north=['low_left', 'low_right'],
        south=['low_left', 'low_right'],
    )
    return layer, exits, links


def test_two_passes_between_the_same_parts_remain_independently_selectable():
    layer, exits, links = _sample()
    rows = study.replay_masks(layer, exits, links, 4)
    assert len(rows) == 12
    capped = {tuple(r['blocked']): r for r in rows if r['domain'] == 'cap'}
    assert capped['north',]['crossings'] == ['south']
    assert capped['south',]['crossings'] == ['north']
    assert capped['north', 'south']['components'] == [['low_left'], ['low_right']]
    assert capped['north', 'south']['opening_ids'] == [[4], [4]]
    assert all(row['connected'] == bool(row['crossings']) for row in rows)


@pytest.mark.parametrize('fault', ['missing', 'endpoint', 'mouth', 'climb'])
def test_bad_incidence_is_rejected_even_if_a_bypass_remains(fault):
    layer, exits, links = _sample()
    if fault == 'missing':
        del links['south']
    elif fault == 'endpoint':
        links['north'] = ['low_left', 'high_right']
    elif fault == 'mouth':
        exits['low_left'] = [9]
    else:
        del links['left']
    with pytest.raises(ArithmeticError):
        study.replay_masks(layer, exits, links, 4)


def test_equal_passage_can_leave_different_ways_out():
    layer = ref.read('symmetric')['layers'][0]
    _, exits, links = _sample()
    for side in ('left', 'right'):
        exits['low_' + side] = []
    for name in ('north', 'south'):
        del links[name]
    rows = study.replay_masks(layer, exits, links, 4)
    a, b = sorted((r for r in rows if not r['connected']), key=lambda r: r['domain'])
    assert a['domain'] == 'cap' and a['opening_ids'] == [[], []]
    assert b['domain'] == 'hull' and b['opening_ids'] == [[4], [4]]


@pytest.mark.parametrize(
    'case,counts', [('symmetric', [3, 12]), ('asymmetric', [6, 12])]
)
def test_complete_selective_closures_match_live_parent_and_validator(case, counts):
    reference = ref.read(case)
    result = study.receipt(case)
    model, _, _ = sweep.fixture(case)
    checked = CheckedTopology(model, topology_certificate(model))
    with patch.object(region_graph, '_load_installed_extension', return_value=None):
        live = study._observe(model, checked, reference, 'python')
    assert all(study.matches_saved(value, result[k]) for k, value in live.items())
    assert result['backends'] == ['python', 'rust']
    assert result['passes'] == sweep.oracle(case)['first_passes_xy_nm']
    assert result['state']['dry_cells'] == []
    assert (result['parent'], result['mouth']) == ('POC-1', 'MOU-1')
    for row, source, count in zip(
        result['layers'], reference['layers'], counts, strict=True
    ):
        parts = row['parts']
        assert set(parts) == set(source['sectors'])
        assert len(row['masks']) == count
        assert len({(r['domain'], tuple(r['blocked'])) for r in row['masks']}) == count
        for mask in row['masks']:
            cap = mask['domain'] == 'cap'
            names = (
                set(source['low_passes']) if cap else {*source['low_passes'], 'upper'}
            )
            assert set(mask['blocked']) | set(mask['crossings']) == names
            assert set(mask['blocked']).isdisjoint(mask['crossings'])
            assert mask['connected'] == bool(mask['crossings'])
            assert len(mask['components']) == (1 if mask['connected'] else 2)
            members = sorted(p for group in mask['components'] for p in group)
            assert members == (['low_left', 'low_right'] if cap else sorted(parts))
            expected = (source['clipped'] if cap else reference['full'])['volume_nm3']
            lo, hi = [
                sum(F(parts[p]['volume_nm3'][i]) for p in members) for i in (0, 1)
            ]
            assert lo <= F(expected[1]) and hi >= F(expected[0])
            for group, oids in zip(
                mask['components'], mask['opening_ids'], strict=True
            ):
                reaches = any(
                    source['sectors'][p]['physical_exit_witnesses'] for p in group
                )
                assert oids == ([result['opening']] if reaches else [])
