"""Exercise both exact reference profiles through the public strict query."""

import pytest

from devtools.benchlab import axial_concavities as study
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', ['python', 'rust'])
@pytest.mark.parametrize(
    'case,family,ends',
    [
        ('deep_narrow_well', 'Pocket', {'upper'}),
        ('long_pore', 'Channel', {'lower', 'upper'}),
    ],
)
def test_atomic_hull_region_and_end_mouth_ownership(case, family, ends, backend):
    if backend not in available_dfnd_backends():
        pytest.skip(f'DFND backend {backend} is unavailable')
    reference = study.read_reference(case)
    observed = study.inspect(study.run(case, backend=backend), reference)
    assert observed['feature'] == family
    assert set(observed['mouth_faces']) == ends
    assert observed['regions'] == 1
