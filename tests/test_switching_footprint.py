"""Verify a physical separator as its transverse cut changes hull face."""

import pytest

from devtools.benchlab import switching_footprint as study
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_switching_face_and_spatial_plane_are_recovered(backend):
    ref = study.reference()
    result = study.observe(ref, backend=backend)
    plane = result['plane']
    assert plane['support_atoms'] == [8, 9, 10]
    assert plane['schedule']['footprint_switches'] == [
        dict(height_nm='5/16', before=['y_min', 'y_max'], after=['y_min', 'x_min']),
    ]
    assert [row['connected'] for row in result['registered']] == [
        row['connected'] for row in ref['slabs']
    ]
