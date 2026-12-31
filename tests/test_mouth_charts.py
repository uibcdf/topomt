from fractions import Fraction as F

import pytest

from topomt.dfnd.mouth_charts import supporting_charts


def test_groups_coplanar_patches_and_keeps_folded_charts_separate():
    xyz = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1)]
    charts = supporting_charts(
        dict(enumerate(xyz)),
        [
            {'id': 9, 'atom_indices': [1, 2, 0]},
            {'id': 5, 'atom_indices': [0, 2, 3]},
            {'id': 4, 'atom_indices': [1, 4, 0]},
        ],
    )
    by_normal = {row['normal']: row for row in charts}
    assert by_normal[0, 0, -1]['patch_ids'] == [5, 9]
    assert len(by_normal[0, 0, -1]['polygon_nm']) == 4
    assert by_normal[0, -1, 0]['patch_ids'] == [4]
    assert all(row['offset_nm'] == F(0) for row in charts)


def test_an_interior_triangle_cannot_make_a_hull_chart():
    xyz = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, -1), (0, 0, 1)]
    with pytest.raises(ValueError, match='supporting plane'):
        supporting_charts(dict(enumerate(xyz)), [{'id': 0, 'atom_indices': [0, 1, 2]}])
