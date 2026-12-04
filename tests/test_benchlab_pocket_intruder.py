"""Check the one-atom pocket-to-void transition against the exact reference."""

import pytest

from docs.content.benchlab.synthetic.pocket_intruder import reference, study
from topomt.dfnd import available_dfnd_backends


@pytest.fixture(scope='module')
def certified():
    return reference.certify_pair()


def test_reference_has_one_region_in_both_models(certified):
    opened, sealed = (certified[key] for key in reference.VARIANTS)
    assert opened.model.atoms == sealed.model.atoms[:-1]
    assert len(opened.model.atoms) == 81
    assert opened.regions == sealed.regions == 1
    assert opened.opening_faces == {(0, 1, 2), (1, 2, 4)}
    assert opened.openings == 1 and not sealed.openings
    assert opened.escapes_along_ray and not sealed.escapes_along_ray


@pytest.mark.parametrize('backend', ['python', 'rust'])
def test_dfnd_keeps_both_face_patches_in_one_mouth(certified, backend):
    if backend not in available_dfnd_backends():
        pytest.skip(f'DFND backend {backend} is unavailable')
    opened, sealed = [
        study.inspect(study.run(name, backend=backend), certified[name])
        for name in reference.VARIANTS
    ]
    assert (opened['feature'], opened['mouths']) == ('Pocket', 1)
    assert opened['mouth_faces'] == [(1, 2, 3), (2, 3, 5)]
    assert opened['hull_witnesses'] == 2
    assert (sealed['feature'], sealed['mouths']) == ('Void', 0)
