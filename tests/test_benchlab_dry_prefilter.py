"""Protect wet and dry graph identities in the experimental early-filter study."""

import pytest

from devtools.benchlab.dry_prefilter import dry_prefilter, geometry_record
from tests.test_dfnd_shared_faces import strict_result


@pytest.mark.parametrize(
    ('system', 'radius', 'hits'),
    [('regular_tetrahedron', 1.4, 0), ('parallel_passages', 20.0, 28)],
)
def test_experimental_filter_preserves_closed_voids_and_dry_banks(system, radius, hits):
    baseline = strict_result(system, radius)
    with dry_prefilter():
        filtered = strict_result(system, radius)
    assert geometry_record(filtered) == geometry_record(baseline)
    cells = filtered.dfnd.dfn.region_graph['cells']
    assert sum(c['rule'] == 'dry_prefilter' for c in cells) == hits
    if system == 'regular_tetrahedron':
        assert [f.feature_type for f in filtered.values()] == ['void']
