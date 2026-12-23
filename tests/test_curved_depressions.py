"""Check matched roof geometry, local normals, and supported wall contrast."""

import gzip
import json
from fractions import Fraction as F

from devtools.benchlab.atomic_junction_reference import LAB
from devtools.benchlab.curved_depressions import (
    PITCH,
    PROBES,
    PROTOCOL,
    fixture,
    reference,
)


def test_bent_roof_exits_and_opposing_wall_spans_with_matched_hull():
    shallow = fixture('shallow')
    deep = fixture('deep')
    assert shallow.domain == deep.domain
    roof = 5 * PITCH
    assert {a.center for a in shallow.atoms if a.center[2] == roof} == {
        a.center for a in deep.atoms if a.center[2] == roof
    }
    for radius in PROBES:
        a, b = reference(shallow, 'shallow', radius), reference(deep, 'deep', radius)
        assert a['chord_blockers'] and b['chord_blockers']
        assert a['minimum_upward_start_nm'] == '3/2'
        assert b['minimum_upward_start_nm'] == '3/8'
        for left, right in zip(a['sections'], b['sections'], strict=True):
            assert left['width_nm'] == right['width_nm']
            assert F(right['depth_nm'][0]) - F(left['depth_nm'][1]) > F(1)
            assert all(wall['kind'] == 'wall' for wall in right['opposing_walls'])
            assert (
                right['shared_fit_escape_limit_nm']
                == left['shared_fit_escape_limit_nm']
            )
            assert F(right['shared_fit_escape_limit_nm'][0]) > max(PROBES)
        assert [p['normal'] for p in a['sections']] == [
            ['0', '1', '0'],
            ['-4/5', '3/5', '0'],
            ['-1', '0', '0'],
        ]


def test_same_mouth_area_and_distributed_owners_at_both_depths():
    with gzip.open(LAB / 'curved_groove' / 'observations_v1.json.gz', 'rt') as stream:
        panel = json.load(stream)
    assert panel['protocol_sha256'] == PROTOCOL
    assert panel['backends'] == ['python', 'rust']
    assert [F(cut['probe_nm']) for cut in panel['cuts']] == list(PROBES)
    for cut in panel['cuts']:
        shallow = cut['models']['shallow']
        deep = cut['models']['deep']
        assert shallow['areas_nm2']['reference'] == deep['areas_nm2']['reference']
        for record in (shallow, deep):
            assert (record['parent'], record['mouth']) == ('POC-1', 'MOU-1')
            assert len(record['owners']) == 3
            assert {o['component'] for o in record['owners']} == {1}
            assert {o['opening'] for o in record['owners']} == {1}
        assert shallow['local_capacity'][0]['type'] == 'groove'
        assert deep['local_capacity'][0]['type'] == 'pocket'
        assert deep['local_capacity'][0]['occlusion'] > 1
