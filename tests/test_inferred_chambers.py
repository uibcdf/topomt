"""Test the bridge from a parent throat query to physical room support."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import inferred_chambers
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_inferred_chambers_delimit_both_sides_of_one_region(backend):
    study = inferred_chambers.study('throat_first', backend=backend)
    start = study['meshes']['20']['start']
    assert start['plane_nm'] == '-1/4'
    assert start['plane_source'] == 'axial_throat'
    assert len(start['shared_regions']) == 1
    (shared,) = start['shared_regions']
    assert start['carriers'][str(shared)] == [16, 17, 18, 19]
    for side in ('left', 'right'):
        room = start['sides'][side]
        assert room['opening']['patch_ids']
        assert F(room['regions_nm3'][str(shared)][0]) > 0
        assert room['reference_region_count'] == 1
    assert study['meshes']['16']['start']['shared_regions'] == []
    separated = study['meshes']['20']['upper']
    assert separated['plane_source'] == 'last_connected_plane'
    assert separated['shared_regions'] == []
    assert (
        separated['sides']['left']['opening']['component_id']
        != (separated['sides']['right']['opening']['component_id'])
    )


def test_a_plane_outside_its_validated_scope_is_rejected():
    with pytest.raises(ValueError, match='first coordinate'):
        inferred_chambers.plane_from_throat(
            {
                'status': 'located',
                'axis_nm': [['0', '0', '0'], ['1', '1', '0']],
                'throat': {'position_nm': ['1/2', '1/2', '0']},
            }
        )
