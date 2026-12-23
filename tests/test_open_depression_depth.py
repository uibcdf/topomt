"""Controls for measuring roof-connected center depth with exact contact."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.open_depression_depth import (
    CASES,
    DEEP,
    GROOVE,
    LAB,
    PROTOCOL,
    RADII,
    SHALLOW,
    STATIONS,
    _roof_column,
)
from devtools.reference_validator.model import Box, Model, point


def test_roof_column_stops_at_first_contact_and_preserves_exact_tangency():
    model = Model.from_spheres(
        [(0, 0, 0)],
        [F(3, 4)],
        F(1, 4),
        domain=Box(point((-2, -2, -2)), point((2, 2, 2))),
    )
    roof, event = _roof_column(model, F(0), F(0))
    assert roof == (F(0), F(0), F(2))
    assert event == {'kind': 'wall', 'distance_nm': ['1', '1'], 'atoms': [0]}

    _, tangent = _roof_column(model, F(1), F(0))
    assert tangent == {'kind': 'wall', 'distance_nm': ['2', '2'], 'atoms': [0]}

    _, free = _roof_column(model, F(3, 2), F(0))
    assert free == {'kind': 'hull', 'distance_nm': ['4', '4'], 'atoms': []}
    assert _roof_column(model, F(3), F(0)) is None


def test_roof_contact_blocks_entry_along_that_vertical():
    model = Model.from_spheres(
        [(0, 0, 1)],
        [F(3, 4)],
        F(1, 4),
        domain=Box(point((-2, -2, -2)), point((2, 2, 2))),
    )
    _, event = _roof_column(model, F(0), F(0))
    assert event == {'kind': 'excluded', 'distance_nm': ['0', '0'], 'atoms': [0]}


def test_depth_panel_separates_depth_lateral_span_and_an_unsampled_mouth():
    protocol = LAB / 'open_depression_depth_protocol.md'
    assert sha256(protocol.read_bytes()).hexdigest() == PROTOCOL
    counts = {SHALLOW: (1, 0), DEEP: (13, 6), GROOVE: (11, 5)}
    panel = {}
    for case, digest in CASES.items():
        with gzip.open(LAB / case / f'{case}_roof_depth_v1.json.gz', 'rt') as stream:
            record = json.load(stream)
        assert record['input_sha256'] == digest
        assert record['protocol_sha256'] == PROTOCOL
        assert record['backends'] == ['python', 'rust']
        cuts = record['cuts']
        assert [cut['radius_angstrom'] for cut in cuts] == list(RADII)
        for cut, expected in zip(cuts, counts[case], strict=True):
            assert cut['families'] == {'mouth': 1, 'pocket': 1}
            stations = cut['stations']
            assert [tuple(row['xy_angstrom']) for row in stations] == list(STATIONS)
            open_rows = [row for row in stations if row['parent'] is not None]
            assert len(open_rows) == expected
            assert all(row['mouth'] == 'MOU-1' for row in open_rows)
            for row in stations:
                lo, hi = map(F, row['first_event']['distance_nm'])
                assert 0 <= hi - lo <= F(1, 2**64)
        panel[case] = cuts

    def center_depth(case):
        return F(panel[case][0]['stations'][0]['first_event']['distance_nm'][0])

    assert center_depth(SHALLOW) < center_depth(GROOVE) < center_depth(DEEP)
    for case in (DEEP, GROOVE):
        for cut in panel[case]:
            spans = cut['halfway_lateral_spans']
            x, y = (F(spans[axis]['span_nm'][0]) for axis in ('x', 'y'))
            if case == DEEP:
                assert F('0.95') < x / y < F('1.05')
            else:
                assert x > 6 * y

    shallow = panel[SHALLOW][1]
    assert shallow['halfway_lateral_spans'] is None
    (missed,) = shallow['missed_openings']
    assert (missed['parent'], missed['mouth']) == ('POC-1', 'MOU-1')
    witness = missed['roof_witness']
    assert witness['roof_nm'] not in [row['roof_nm'] for row in shallow['stations']]
    lo, hi = map(F, witness['first_event']['distance_nm'])
    assert F('0.0094') < lo <= hi < F('0.0095')
