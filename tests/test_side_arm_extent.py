import gzip
import json
from fractions import Fraction
from hashlib import sha256

from devtools.benchlab.wide_side_window import CASE
from devtools.reference_validator.verify._interval import _exact, _Interval
from topomt.tools.features import FeatureExtentReference


def test_region_union_error_is_bounded_even_when_the_best_label_is_ambiguous():
    ref = FeatureExtentReference(
        {0: (6, 2), 1: (1, 8), 2: ((2, 4), 3)},
        unit='nm**3',
        support_key='regions',
        reference_key='distal',
    )
    scores = ref.compare([0], support_key='regions')
    assert scores['minimum_union_error'] == (5, 6)
    assert scores['missed'] == (3, 5)
    assert scores['excess'] == (2, 2)
    assert scores['symmetric_difference'] == (5, 7)
    assert scores['purity'] == (Fraction(3, 4),) * 2
    assert scores['coverage'] == (Fraction(6, 11), Fraction(6, 9))


def test_section_contacts_require_proven_one_sided_regions():
    from devtools.benchlab.side_arm_extent import reference_cut

    edge = dict(region_ids=[0, 1], patch_ids=[2, 4], seam_ids=[8])
    upper = {0: _exact(0), 1: _exact(2)}
    lower = {0: _exact(4), 1: _exact(0)}
    cut = reference_cut(upper, lower, [edge])
    assert cut == dict(
        upper_ids=[1],
        lower_ids=[0],
        straddling_ids=[],
        unresolved_ids=[],
        crossings=[edge],
    )
    lower[1] = _Interval(Fraction(0), Fraction(1, 10**12))
    cut = reference_cut(upper, lower, [edge])
    assert cut['unresolved_ids'] == [1] and cut['crossings'] is None
    lower[1] = _exact(1)
    cut = reference_cut(upper, lower, [edge])
    assert cut['straddling_ids'] == [1] and cut['crossings'] is None


def test_five_gates_distinguish_a_representable_section_from_a_complete_depth_cut():
    from devtools.benchlab.side_arm_extent import (
        LAB,
        PROTOCOL_SHA,
        STATES,
    )

    saved = json.loads(gzip.decompress((CASE / 'extent_v1.json.gz').read_bytes()))
    assert (
        saved['protocol_sha256']
        == sha256((CASE / 'extent_protocol.md').read_bytes()).hexdigest()
        == PROTOCOL_SHA
    )
    assert set(saved['cases']) == set(STATES)
    expected = {
        'blind': (1, 18, 2, [8]),
        'wide': (1, 22, 6, []),
        'rejoined_left_blocked': (1, 19, 4, [7]),
        'rejoined': (2, 22, 8, []),
        'plugged': (0, 16, 0, []),
    }
    for state, case in saved['cases'].items():
        windows, distal_count, crossings, exact_depths = expected[state]
        cut = case['reference_cut']
        assert case['windows'] == windows
        assert (
            len(cut['upper_ids']) == distal_count and len(cut['crossings']) == crossings
        )
        assert not cut['straddling_ids'] and not cut['unresolved_ids']
        assert case['union_error_floor_nm3'] == ['0', '0']
        assert [
            r['depth']
            for r in case['cuts']
            if r['scores']['symmetric_difference'] == ['0', '0']
        ] == exact_depths
        raw = (LAB / case['graph_source']).read_bytes()
        assert sha256(raw).hexdigest() == case['graph_sha256']
        source = json.loads(gzip.decompress(raw))[state]['python']
        assert source['result_key'] == case['result_key']
        ref = FeatureExtentReference(
            {
                int(i): (row['upper'], row['lower'])
                for i, row in case['region_volumes_nm3'].items()
            },
            unit=case['unit'],
            support_key=case['support_key'],
            reference_key=case['reference_key'],
        )
        selections = [*case['cuts'], case['off_transit']]
        if case['enclosed'] is not None:
            selections.append(case['enclosed'])
        for selection in selections:
            measured = ref.compare(selection['ids'], support_key=case['support_key'])
            for key, saved_bounds in selection['scores'].items():
                assert saved_bounds == (
                    list(map(str, measured[key])) if measured[key] is not None else None
                )
    closed = saved['cases']['plugged']
    assert not closed['cuts'] and closed['enclosed']['scores'][
        'symmetric_difference'
    ] == ['0', '0']
    wide = saved['cases']['wide']
    best = min(
        wide['cuts'], key=lambda r: Fraction(r['scores']['symmetric_difference'][1])
    )
    assert best['depth'] == 9 and set(wide['tip_ids']) <= set(best['ids'])
    assert Fraction(best['scores']['missed'][0]) > Fraction(44, 100_000)
    assert Fraction(best['scores']['excess'][0]) > Fraction(3, 1000)


def test_live_wide_integrals_and_public_depth_tree_reproduce_the_stored_result():
    from devtools.benchlab.side_arm_extent import observe

    saved = json.loads(gzip.decompress((CASE / 'extent_v1.json.gz').read_bytes()))[
        'cases'
    ]['wide']
    actual = observe('wide')
    for row in (actual, saved):
        for key in ('scientific_attribution', 'depth_attribution'):
            assert row.pop(key)['references']
    assert json.loads(json.dumps(actual)) == saved
