"""Distinguish a shared sampling grid from a persistent arm-exclusive section."""

from fractions import Fraction as F

import pytest

from devtools.benchlab.bend_section_reference import CellSections
from devtools.benchlab.section_persistence import throughout
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate


def _slit():
    domain = Box(point([-1, F(-1, 4), -1]), point([1, F(1, 4), 1]))
    model = Model.from_spheres([[0, 0, 0]], [F(3, 16)], F(1, 8), domain=domain)
    return CellSections(model, topology_certificate(model))


def test_two_clear_end_planes_do_not_prove_persistence():
    checked = _slit()
    n = (0, 0, 1)
    heights = [F(-1, 2), F(0), F(1, 2)]
    assert [len(checked.cut(point([0, 0, h]), n).parts) for h in heights] == [1, 2, 1]
    result = throughout(checked, n, heights[0], heights[-1])
    assert result['status'] == 'counterexample'
    assert result['pieces'] == 2 and F(result['level_nm']) == 0


def test_proof_includes_planes_within_the_interval_and_handles_axis_reversal():
    checked = _slit()
    for sign in (-1, 1):
        result = throughout(checked, (0, 0, sign), F(3, 8), F(7, 8))
        assert result['status'] == 'proved'
        assert result['blocks'][0]['edges'] > 0
        assert F(result['blocks'][0]['lo_nm']) == F(3, 8)
        assert F(result['blocks'][-1]['hi_nm']) == F(7, 8)
    with pytest.raises(ValueError, match='axis'):
        throughout(checked, (1, 1, 0), F(0), F(1, 2))
    with pytest.raises(ValueError, match='interval'):
        throughout(checked, (0, 0, 1), F(1, 2), F(1, 2))


def test_connected_ends_with_an_off_center_split_cannot_pass():
    checked = _slit()
    result = throughout(checked, (0, 0, 1), F(-1, 3), F(5, 6))
    assert result['status'] in ('counterexample', 'unresolved')


def test_y_gate_grid_is_anchored_at_the_mouth_and_rejects_contact():
    from devtools.benchlab.y_common_planes import shared_pair

    # Positive multiples of the spacing back from the mouth.
    assert shared_pair(F(1, 4), F(1), F(1, 4), lambda h: 1)['gate_nm'] == '1/2'
    assert shared_pair(F(3, 8), F(1), F(1, 4), lambda h: 1)['gate_nm'] == '1/2'
    assert shared_pair(F(-3, 4), F(0), F(1, 4), lambda h: 1)['gate_nm'] == '-1/2'
    assert (
        shared_pair(F(1, 4), F(1), F(1, 4), lambda h: 2 if h == F(1, 2) else 1)[
            'gate_nm'
        ]
        is None
    )
    with pytest.raises(ValueError, match='spacing'):
        shared_pair(F(1, 4), F(1), F(0), lambda h: 1)


def test_split_strip_needs_both_free_segments_and_a_blocked_sheet():
    from devtools.benchlab.section_persistence import prove_split

    checked = _slit()
    n = (0, 0, 1)
    proof = prove_split(checked, n, F(-1, 8), F(1, 8))
    assert proof['status'] == 'proved'
    assert proof['coordinate'] == 0 and F(proof['level_nm']) == 0
    assert len(proof['segments_nm']) == 2 and proof['vertices'] > 0
    assert prove_split(checked, n, F(-1, 8), F(1, 4))['status'] == 'unresolved'
    fail = throughout(checked, n, F(0), F(3, 4))
    assert fail['status'] == 'counterexample' and F(fail['level_nm']) == 0


def test_transition_search_preserves_samples_without_assuming_monotonicity():
    from devtools.benchlab.y_common_planes import bracket

    result = bracket(F(0), F(1, 20), lambda h: 2 if h < F(1, 30) else 1)
    a, b = map(F, result['bounds_nm'])
    assert a < F(1, 30) <= b and b - a < F(1, 10**9)
    assert 2 < len(result['samples']) <= 34
    for f in (
        lambda h: 1,
        lambda h: 2,
        lambda h: 3 if h == F(1, 40) else 2 if not h else 1,
    ):
        assert bracket(F(0), F(1, 20), f)['status'] == 'unresolved'


def test_clear_and_blocked_link_graphs_give_one_sided_guarantees():
    from devtools.benchlab.section_persistence import edge_cover

    checked = _slit()
    n = (0, 0, 1)
    assert edge_cover(checked, n, F(-1, 8), F(1, 8), 'split')['status'] == 'proved'
    assert (
        edge_cover(checked, n, F(-1, 8), F(1, 8), 'connected')['status'] == 'unresolved'
    )
    assert edge_cover(checked, n, F(1, 4), F(1, 2), 'split')['status'] == 'unresolved'
    assert edge_cover(checked, n, F(1, 4), F(1, 2), 'connected')['status'] == 'proved'
    for kind in ('split', 'connected'):
        assert edge_cover(checked, n, F(0), F(1, 2), kind)['status'] == 'unresolved'


def test_frozen_common_planes_retain_failures_and_check_each_mouth():
    from devtools.benchlab.y_common_planes import CASE, _read, load_prior

    prior = load_prior()
    record = _read(
        CASE / 'common_planes_v1.json.gz',
        '79901aabd5c4efc78a2fddef28ac019349e15f73407527775eda4eb483c8c28b',
    )
    assert record['public'] == prior['public'] and record['bend'] == prior['bend']
    assert record['witnesses'] == prior['witnesses']
    assert record['witnesses']['checked_node_witnesses'] == 85
    assert set(record['comparisons']) == {'1', '0.5', '0.01', 'limit'}
    for key, comparison in record['comparisons'].items():
        first, second = comparison['cuts'].values()
        assert first['box_nm'] == second['box_nm']
        assert comparison['difference_A3'] == ['0', '0']
        for name, row in comparison['cuts'].items():
            for k, gate in row['gates'].items():
                limit = record['limits'][k]
                assert limit['status'] == 'bounded'
                assert (
                    F(limit['support'][name]['other_nm'])
                    < F(gate['gate_nm'])
                    < F(limit['opening_nm'])
                )
                if key != 'limit':
                    step = F(key) / 10
                    assert (F(limit['opening_nm']) - F(gate['gate_nm'])) % step == 0
                    assert [s['pieces'] for s in gate['samples'][-2:]] == [1, 1]
            assert row['inside'] == [[]] and row['caps'] == {
                str(i): [[i]] for i in (1, 2, 3)
            }
            assert row['contains_origin'] and not any(row['contains_distal'].values())
    assert not any(record['center_passes'].values())
    west = record['limits']['2']
    assert west['sheet']['status'] == west['spine']['status'] == 'unresolved'
    assert west['exclusion']['status'] == west['persistence']['status'] == 'proved'
    assert west['search']['status'] == 'bracketed'
    assert len(west['search']['samples']) == 34
    assert F(record['comparisons']['limit']['shell_A3']) < F(1, 10**6)


def test_replay_western_brackets_and_rebuild_the_three_limiting_caps():
    from devtools.benchlab import y_cut_study as source
    from devtools.benchlab.y_common_planes import CASE, _read

    record = _read(
        CASE / 'common_planes_v1.json.gz',
        '79901aabd5c4efc78a2fddef28ac019349e15f73407527775eda4eb483c8c28b',
    )
    west = record['limits']['2']
    model, _ = source.input_profile(source.Y)
    lo = min(F(c['lo_nm']) for c in west['support'].values())
    a, b = map(F, west['bounds_nm'])
    assert lo < a < b and b - a < F(1, 10**9)
    samples = west['search']['samples']
    assert a == max(F(r['level_nm']) for r in samples if r['pieces'] == 2)
    assert b == min(F(r['level_nm']) for r in samples if r['pieces'] == 1)
    for key, left, right in [('exclusion', lo, a), ('persistence', b, b + F(1, 20))]:
        for block in west[key]['blocks']:
            assert F(block['lo_nm']) == left
            assert (len(block['groups']) > 1) == (key == 'exclusion')
            left = F(block['hi_nm'])
        assert left == right
    graph, _, _ = source.frozen()
    data, _ = source._receive(model, graph)
    slab = source.SlabExits(
        model, lambda p: source._opening(graph, source.locate(data, p))
    )
    gates = {
        int(k): dict(normal=v['normal'], gate_nm=v['bounds_nm'][1])
        for k, v in record['limits'].items()
    }
    box, result = source.geometry.reconstruction(slab, gates)
    assert box is not None and result['status'] == 'connected'
    assert result['caps'] == {k: [[k]] for k in gates}
    assert [list(map(str, p)) for p in (box.lower, box.upper)] == record['comparisons'][
        'limit'
    ]['cuts']['ascending_ties']['box_nm']
