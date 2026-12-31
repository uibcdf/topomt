"""Check lineage and strict attribution before reading saved shell studies."""

from collections import Counter
from fractions import Fraction as F

import pytest

from devtools.benchlab import shell_replay as replay
from devtools.reference_validator.model import record_digest

PANEL = {
    'hollow_sphere_void': (
        [2, 3, 1, 0, 0, 0],
        'a390dc451aaf7733d402e8773c9dcdba8bdec910a215e1893eef49b9a5bf5343',
    ),
    'hollow_sphere_pocket': (
        [1, 1, 0, 0],
        '2a088b9675a94e57a59840e3fa0f133f0b9aa0280d7435476b528efd9c86b703',
    ),
    'hollow_sphere_leaky': (
        [77, 4, 1, 0, 0, 0],
        '57d8a96b0ef4e790bb89d34aed16e613182135544a6f4424b3c3e809764fe02f',
    ),
    'pathological_undersampled_sphere': (
        [3, 1, 0, 0],
        '7a1279a693ac7ff94c7ef40e6e38a53d4ae68878302aaf9125d59cd1ba1eeb98',
    ),
    'two_openings_open': (
        [2, 2, 1, 1, 0, 0],
        '001c3a8c00d2816cab04dc08c23d850fb61dc0832488e5eaa3d0cf85d9505563',
    ),
}


@pytest.mark.parametrize('case', PANEL)
def test_archived_graphs_and_public_parents_follow_the_reference(case):
    row = replay.read(case)
    counts, digest = PANEL[case]
    assert record_digest(row) == digest
    model = replay.source(case)
    radius = model.atoms[0].radius
    for name in ('seal', 'loss'):
        a, b = row[name + '_A']
        distance = F(row[name + '_distance_squared_nm2'])
        assert (
            (radius + replay.probe_nm(model, a)) ** 2
            < distance
            < (radius + replay.probe_nm(model, b)) ** 2
        )
    for ref, result, n in zip(row['cuts'], row['observed'], counts, strict=True):
        assert ref['probe_A'] == result['probe_A']
        assert (
            n
            == len(ref['openings'])
            == result['openings']
            == len(set(result['opening_ids']))
        )
        assert ref['regions'] == result['regions'] == int(ref['origin_free'])
        assert result['dry']['cells'] > 0
        if not ref['regions']:
            assert (
                result['public_families'] == {}
                and result['center']['access'] == 'excluded'
            )
            assert not ref['wall_sites']
            continue
        assert ref['wall_sites'] == list(range(row['atom_count']))
        assert set(result['support']) <= set(ref['wall_sites'])
        assert result['public_families'] == (
            {'channel': 1, 'mouth': n}
            if n >= 2
            else {'pocket': 1, 'mouth': 1}
            if n
            else {'void': 1}
        )
        assert result['center']['access'] == ('open' if n else 'enclosed')
        assert len(set(result['mouth_ids'])) == n


@pytest.mark.parametrize('case', ['hollow_sphere_void', 'hollow_sphere_leaky'])
def test_split_has_two_children_and_a_distinct_continuation(case):
    row = replay.read(case)
    first, second = row['observed'][:2]
    pairs = second['to_previous']
    counts = Counter(parent for _, parent in pairs)
    assert set(counts) <= set(first['opening_ids'])
    assert {child for child, _ in pairs} == set(second['opening_ids'])
    assert sorted(counts.values()) == [1] * (len(pairs) - 2) + [2]


def test_live_sparse_shell_with_three_openings():
    row = replay.read('pathological_undersampled_sphere')
    assert replay.replay({**row, 'cuts': row['cuts'][:1]}) == row['observed'][:1]


def test_distinct_openings_can_share_a_plane_and_one_predecessor():
    previous = dict(openings=[{'planes': [7, 9]}])
    current = dict(
        openings=[{'planes': [7]}, {'planes': [7, 9]}], previous_opening_indices=[0, 0]
    )
    assert replay.inheritance(previous, current, [4], [1, 2]) == [[1, 4], [2, 4]]
    current['previous_opening_indices'] = [0, 1]
    with pytest.raises(ValueError, match='predecessor'):
        replay.inheritance(previous, current, [4], [1, 2])


def test_duplicate_witness_assignments_or_wrong_faces_cannot_pass():
    previous = dict(openings=[{'planes': [7, 9]}])
    current = dict(
        openings=[{'planes': [7]}, {'planes': [7, 9]}], previous_opening_indices=[0, 0]
    )
    with pytest.raises(ValueError, match='bijection'):
        replay.inheritance(previous, current, [4], [1, 1])
    current['openings'][0]['planes'] = [10]
    with pytest.raises(ValueError, match='predecessor'):
        replay.inheritance(previous, current, [4], [1, 2])
