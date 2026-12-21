"""Exercise the delivered motif queries on reserved small controls."""

import pytest

from devtools.benchlab import motif_qualification as study
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_public_motif_queries_on_reserved_geometries(backend):
    results, timings = study.qualify(backend=backend)
    saved = study._read(
        study.narrow.CASE / 'motif_qualification_v1.json.gz',
        '388b21d268822df47a4c3af0c4e947c47856ea9c9c4d569d2eb732b182305282',
    )
    assert results == saved['cases']
    assert results['narrow_junction_arm']['degrees'] == [[3]]
    assert results['rejoining_side_arm']['junction_status'] == 'unavailable'
    assert results['near_closure']['lower']['route_status'] == 'measured'
    assert results['near_closure']['upper']['route_reason'] == 'blocked_route'
    assert all(
        row['detection_s'] > 0 and row['registration_s'] > 0 for row in timings.values()
    )
