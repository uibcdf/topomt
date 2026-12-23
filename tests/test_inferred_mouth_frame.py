"""Check the exact transverse direction and the frozen frame-inference panel."""

import gzip
import json
from fractions import Fraction as F

from devtools.benchlab.curved_depressions import PROBES
from devtools.benchlab.inferred_mouth_frame import CASE, PROTOCOL
from devtools.benchlab.mouth_frame import _supported_chord, transverse
from devtools.reference_validator.model import Box, Model, point


def test_transverse_returns_an_exact_unit_ray_at_a_rational_bend():
    direction = transverse(point((F(3, 8), F(1, 2), 0)), (0, 1))
    assert sum(x * x for x in direction) == 1
    assert direction in (point((-F(4, 5), F(3, 5), 0)), point((F(4, 5), -F(3, 5), 0)))


def test_a_clear_straight_span_keeps_end_spurs_out_of_the_frame():
    box = Box(point((-3, -3, -3)), point((3, 3, 0)))
    model = Model.from_spheres([], [], F(1, 5), domain=box)
    path = [
        point(p)
        for p in ((-2, -F(1, 4), 0), (-2, 0, 0), (0, 0, 0), (2, 0, 0), (2, -F(1, 4), 0))
    ]
    chord = _supported_chord(
        model, path, [0.0, 0.25, 2.25, 4.25, 4.5], (0.9, 2.25, 3.6)
    )
    assert chord['start_nm'] == ['-2', '0', '0']
    assert chord['end_nm'] == ['2', '0', '0']
    assert chord['max_displacement_nm'] == ['0', '0']


def test_inferred_frames_preserve_bends_and_abstain_on_the_compact_control():
    with gzip.open(CASE / 'inferred_frame_v1.json.gz', 'rt') as stream:
        panel = json.load(stream)
    assert panel['backends'] == ['python', 'rust']
    assert panel['protocol_sha256'] == PROTOCOL
    models = panel['models']
    for probe in map(str, PROBES):
        shallow, deep = (models[name]['cuts'][probe] for name in ('shallow', 'deep'))
        a, b = (cut['frame'] for cut in (shallow, deep))
        assert a['path_nm'] == b['path_nm']
        assert a['supported_chord'] is b['supported_chord'] is None
        assert not a['endpoint_chord_free'] and not b['endpoint_chord_free']
        for cut in (shallow, deep):
            assert (cut['parent'], cut['mouth']) == ('POC-1', 'MOU-1')
            assert all(
                section['status'] == 'accepted' for section in cut['frame']['sections']
            )
            assert all(row['within_trial_angle'] for row in cut['comparison'])
        for x, y in zip(a['sections'], b['sections'], strict=True):
            assert x['normal'] == y['normal']
            assert x['width_nm'] == y['width_nm']
            assert F(x['depth_over_width'][1]) < F(y['depth_over_width'][0])

    (straight,) = models['straight']['cuts'].values()
    assert not straight['frame']['passes_chord_screen']
    assert straight['frame']['supported_chord']['max_displacement_nm'] == ['0', '0']
    assert all(row['transverse_error_deg'] < 0.01 for row in straight['comparison'])
    assert (
        sum(row['original_secant_error_deg'] > 20 for row in straight['comparison'])
        == 2
    )
    (compact,) = models['compact']['cuts'].values()
    assert compact['mouth'] == 'MOU-1'
    assert compact['frame']['status'] == 'no_longitudinal_route'
