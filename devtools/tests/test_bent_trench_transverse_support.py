from fractions import Fraction as F

from devtools.benchlab import bent_trench_transverse_support as support
from devtools.benchlab.asymmetric_chamber import _read


def test_section_persistence_keeps_a_lateral_piece_and_leaves_a_short_branch():
    witnesses = [{1, 2, 8}, {1, 2}, {1, 2, 9}]
    assert support.select_parts(witnesses, every=False) == {1, 2, 8, 9}
    assert support.select_parts(witnesses, every=True) == {1, 2}


def test_reachability_stays_inside_the_selected_parts():
    edges = [(1, 2), (2, 8), (8, 3)]
    assert support.reached({1}, {1, 2, 3}, edges) == {1, 2}
    assert support.reached({1, 3}, {1, 2, 3}, edges) == {1, 2, 3}


def test_repeated_sections_recover_the_cleft_without_the_grooves_false_extension():
    case = support.coverage.CASE
    coarse = _read(
        case / 'transverse_coarse_v1.json.gz',
        '807426ddb22b93517fb7a24912fc3fc366740c69edd61b10a918e5eb4666319c',
    )
    refined = _read(
        case / 'transverse_refined_v1.json.gz',
        '3e15f6d2d5e3e4190d00934dc684724e1ebdfe2a5c2f134fbcb5a871308e8211',
    )
    assert coarse['state'] == refined['state']
    variants = []
    far_end_trials = 0
    for data in (coarse, refined):
        assert data['chain_sha256'] == support.RECEIPTS[data['layout']]
        for name, trial in data['trials'].items():
            every = trial['every']
            variants.append(every)
            assert F(every['cores']['cleft']['fraction']) == 1
            assert F(every['cores']['groove']['fraction']) == F(13, 15)
            assert every['groove_far_end_nm3'] == ['0', '0']
            assert every['parts']['overlap'] == []
            far_end_trials += F(trial['any']['groove_far_end_nm3'][0]) > 0
            for label, row in data['support'].items():
                qualified = set(row['chain']['parts'])
                for slab in row['layouts'][name]:
                    qualified.update(
                        set.intersection(
                            *[
                                {int(i) for i in section['parts']}
                                for section in slab['sections']
                            ]
                        )
                    )
                assert set(every['parts'][f'{label}_only']) <= qualified
    assert far_end_trials == 3
    for share in ('cleft_only', 'groove_only', 'overlap', 'outside'):
        assert max(F(v['shares'][share][0]) for v in variants) <= min(
            F(v['shares'][share][1]) for v in variants
        )
