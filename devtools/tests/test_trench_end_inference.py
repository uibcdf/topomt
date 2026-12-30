import gzip
import json
from fractions import Fraction as F

import pytest

from devtools.benchlab import slotted_trench_reference as ref
from devtools.benchlab.trench_end_inference import projection_layers, shell_ends


@pytest.mark.parametrize(
    ('name', 'shape'),
    [
        ('shallow', 'groove_candidate'),
        ('deep', 'cleft_candidate'),
        ('boundary', 'unresolved'),
    ],
)
def test_shell_end_planes_are_inferred_between_roof_and_tip(name, shape):
    model = ref.fixture(name, ref.PROBES[0])
    result = shell_ends(model, (0, 1))
    assert result['status'] == 'measured'
    assert result['shape'] == shape
    assert F(result['strip_length_nm']) == F(17, 16)
    left, right = result['ends']
    assert -F(left['offset_nm']) == F(right['offset_nm'])
    assert F(right['offset_nm']) != F(37, 64)
    for end in result['ends']:
        lower, upper = map(F, end['offset_bounds_nm'])
        assert lower < F(end['offset_nm']) < upper


def test_projected_candidates_require_strict_separation_along_a_tangent():
    def points(rows):
        return [tuple(map(F, row)) for row in rows]

    centers = points([(-1, 0, 0), (0, 0, 0), (1, 0, 0)])
    near = points([(-1, 0, 0), (F(-1, 2), 1, 0)])
    distal = points([(F(1, 2), 1, 1), (1, 1, 1)])
    assert projection_layers(centers, near, distal, (0, 1)) == [(0, F(0), 1)]
    assert projection_layers(centers, distal, near, (0, 1)) == [(0, F(0), -1)]


def _receipt(filename):
    with gzip.open(
        ref.CASE / f'{filename}_v1.json.gz', 'rt', encoding='utf-8'
    ) as handle:
        return json.load(handle)


@pytest.mark.parametrize('case', ['shallow', 'deep', 'boundary'])
def test_inferred_caps_match_the_parent_within_their_smaller_distal_support(case):
    earlier = _receipt(f'trench_ends_{case}')
    new = _receipt(f'trench_end_inference_{case}')
    partition = new['terminal_partition']
    assert all(new['independent_checks'].values())
    assert new['base_state'] == earlier['state']
    assert partition['opening_ids'] == [1]
    assert partition['distal_are_separate_components'] == [False, False]
    assert all(not row['enclosed_ids'] for row in new['sweep']['samples'])
    old_bands = earlier['partition']['band_volumes_nm3']
    for new_bound, old_bound in zip(
        partition['distal_nm3'], (old_bands[0], old_bands[-1]), strict=True
    ):
        assert 0 < F(new_bound[0]) <= F(new_bound[1]) < F(old_bound[0])


@pytest.mark.parametrize(('case', 'count'), [('lateral', 1), ('paired', 2)])
def test_inferred_recesses_recover_the_reference_support_and_survive_closure(
    case, count
):
    data = _receipt(f'trench_end_inference_{case}')
    previous, contact = data['sweep']['samples']
    assert previous['enclosed_ids'] == []
    assert F(contact['probe_nm']) == F(1, 8)
    assert len(contact['enclosed_ids']) == count
    assert len(contact['open_ids']) == 1
    evidence = data['independent_checks']
    assert all(evidence.values()) and all(evidence['matched_cut_names'])
    assert len(set(evidence['matched_cut_names'])) == count
    assert data['recess_partition']['opening_ids'] == [1]
    assert data['recess_partition']['distal_are_separate_components'] == [True] * count
    assert len({tuple(volume) for volume in data['closed_nm3']}) == 1
    assert all(F(volume[0]) > 0 for volume in data['closed_nm3'])
