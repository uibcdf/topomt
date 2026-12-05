"""Replay new catalog profiles against the frozen independent incidence."""

import pytest

from devtools.benchlab import catalog_topology as study
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', ['python', 'rust'])
@pytest.mark.parametrize(
    'case,probe',
    [
        (case, profile['probe_angstroms'])
        for case in study.CASES
        for profile in study.read_reference(case)['profiles']
    ],
)
def test_strict_catalog_profiles_preserve_physical_regions_and_openings(
    case, probe, backend
):
    if backend not in available_dfnd_backends():
        pytest.skip(f'DFND backend {backend} is unavailable')
    reference = study.read_reference(case)
    profile = next(p for p in reference['profiles'] if p['probe_angstroms'] == probe)
    study.inspect(study.run(case, probe, backend=backend), reference, profile)
