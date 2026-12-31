from fractions import Fraction as F

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.bent_trench_coverage import CASE
from devtools.benchlab.bent_trench_extent import remainder_groups


def test_remainder_follows_only_unassigned_portals_and_keeps_shared_support():
    parts = {i: {'opening_ids': [1] if i in (2, 7) else []} for i in range(1, 8)}
    assigned = {'cleft': {1, 6}, 'groove': {5, 6}}
    edges = [(1, 2), (2, 3), (3, 5), (1, 4), (4, 6), (5, 7)]
    assert remainder_groups(parts, assigned, edges) == [
        dict(parts=[2, 3], contacts=['cleft', 'groove'], opening_ids=[1]),
        dict(parts=[4], contacts=['cleft', 'groove'], opening_ids=[]),
        dict(parts=[7], contacts=['groove'], opening_ids=[1]),
    ]


def test_remainder_does_not_connect_through_the_ocean():
    parts = {i: {'opening_ids': [1]} for i in range(2)}
    assigned = {'cleft': set(), 'groove': set()}
    assert remainder_groups(parts, assigned, []) == [
        dict(parts=[0], contacts=[], opening_ids=[1]),
        dict(parts=[1], contacts=[], opening_ids=[1]),
    ]


def test_guarded_transition_reconciles_the_pocket_and_preserves_both_cores():
    data = _read(
        CASE / 'extent_v1.json.gz',
        '65384c1106a5a2a962da84f9a03c252fa15bd8024e1a52e284d4d7ebbe463b93',
    )
    coarse, refined = data['coarse'], data['guarded_layout']
    for layout in (coarse, refined):
        assert layout['trials']['three'] == layout['trials']['four']
    before = coarse['trials']['three']['baseline']
    trial = refined['trials']['three']
    subdivided, guarded = trial['baseline'], trial['guarded']
    assert F(subdivided['shares']['overlap'][0]) > 0
    assert F(subdivided['groove_far_end_nm3'][0]) > 0
    assert before['parts']['overlap'] == guarded['parts']['overlap'] == []
    assert before['groove_far_end_nm3'] == guarded['groove_far_end_nm3'] == ['0', '0']
    assert before['cores'] == guarded['cores']
    assert F(guarded['shares']['outside'][0]) > F(before['shares']['outside'][1])
    assert all(
        row['by_connectivity'] == ['0', '0'] for row in trial['losses_nm3'].values()
    )
    for label, slab in refined['guard_slabs'].items():
        lo, hi = map(F, slab['reference_nm3'])
        a, b = map(F, slab['volume_nm3'])
        assert lo <= a <= b <= hi
        assert F(trial['losses_nm3'][label]['in_slab'][1]) <= hi
    by_witness = []
    for record, layout in ((before, coarse), (guarded, refined)):
        total = tuple(
            sum(F(row[i]) for row in record['volume_nm3'].values()) for i in (0, 1)
        )
        lo, hi = map(F, layout['total_nm3'])
        assert max(lo, total[0]) <= min(hi, total[1])
        outside = set(record['parts']['outside'])
        assert outside == {i for row in record['remainder'] for i in row['parts']}
        assert all(w['status'] == 'unassigned' for w in record['witnesses'])
        groups = {
            tuple(row['witnesses']): row
            for row in record['remainder']
            if row['witnesses']
        }
        assert set(groups) == {('narrow_end',), ('elbow',), ('wide_end',)}
        assert groups['elbow',]['contacts'] == ['cleft', 'groove']
        assert all(row['opening_ids'] == [data['opening']] for row in groups.values())
        by_witness.append(groups)
    before_groups, after_groups = by_witness
    for name in ('narrow_end', 'wide_end'):
        lo, hi = map(F, before_groups[name,]['volume_nm3'])
        a, b = map(F, after_groups[name,]['volume_nm3'])
        assert max(lo, a) <= min(hi, b)
    assert F(after_groups['elbow',]['volume_nm3'][0]) > F(
        before_groups['elbow',]['volume_nm3'][1]
    )
