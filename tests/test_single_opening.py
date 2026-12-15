"""Follow fixed probes from independent controls to public strict features."""

import gzip
import json
from fractions import Fraction as F

import pytest

from devtools.benchlab.single_opening import ARCHIVE, GROOVE, SHELL, WELL, replay
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case', [SHELL, WELL, GROOVE])
def test_whole_hull_escape_and_public_ownership(case, backend):
    study = replay(case, backend=backend)
    small, large = study['profiles']
    assert len(small['parents']) == 1
    assert small['parents'][0]['type'] == 'pocket'
    assert len(small['parents'][0]['mouths']) == 1
    assert all(s['access'] == 'open' for s in small['stations'].values())
    anchor = {SHELL: 'origin', WELL: 'axis', GROOVE: 'midpoint'}[case]
    rays = small['stations'][anchor]['rays']
    assert sum(e['kind'] == 'hull' for e in rays.values()) == 1
    fit_lo, fit_hi = map(F, study['fit_nm'][anchor])
    assert fit_hi - fit_lo <= F(1, 2**64)
    assert {k: v['nm'] for k, v in small['stations'].items()} == {
        k: v['nm'] for k, v in large['stations'].items()
    }
    if case == SHELL:
        assert large['stations']['origin']['access'] == 'enclosed'
        assert large['parents'][0]['type'] == 'void'
        assert large['parents'][0]['max_hops'] is None
        assert not large['parents'][0]['mouths']
        assert study['cover']['status'] == 'unresolved'
        assert F(study['escape_nm']['origin'][1]) < F(large['probe_nm']) < fit_lo
    else:
        assert study['cover']['status'] == 'no_trapping'
        assert study['escape_nm'] == study['fit_nm']
        for parent in large['parents']:
            assert parent['type'] == 'pocket' and parent['max_hops'] == 4
            assert len(parent['mouths']) == 1
        if case == WELL:
            assert large['stations']['axis']['access'] == 'excluded'
            assert not large['stations']['axis']['rays']
            assert len(large['parents']) == 2
            assert F(small['probe_nm']) < fit_lo <= fit_hi < F(large['probe_nm'])
            for cut in (small, large):
                for label in ('REG-1', 'REG-2'):
                    boundary = cut['stations'][label]
                    inside = cut['stations'][label + ' inside']
                    assert boundary['hull'] == 'boundary'
                    assert inside['hull'] == 'interior'
                    assert inside['feature_id'] == boundary['feature_id']
                    assert F(inside['rays']['+z']['distance_nm'][0]) > 0
            assert (
                len({large['stations'][k]['feature_id'] for k in ('REG-1', 'REG-2')})
                == 2
            )
        else:
            assert len(large['parents']) == 1
            for profile in (small, large):
                assert profile['stations']['midpoint']['rays']['+z']['kind'] == 'hull'
    archived = json.loads(gzip.decompress(ARCHIVE.read_bytes()))[case]
    # Each run owns its software versions and session. Compare the scientific
    # payload separately and require the same methods on both records.
    for payload in (archived, study):
        credit = payload.pop('scientific_attribution')
        assert {'geometry', 'dfnd', 'component_analysis'} <= {
            ref['context']['method'] for ref in credit['references']
        }
    assert study == archived
