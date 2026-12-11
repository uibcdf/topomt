import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.asymmetric_chamber import CASE, _pick_boundary, asymmetric_model
from devtools.benchlab.chamber_boundary_area import area_bounds
from devtools.benchlab.chamber_boundary_sections import _rectangle
from devtools.reference_validator.model import Atom, Box, Model, point


def _model(center, radius):
    hull = Box(point((-2, -2, -2)), point((2, 2, 2)))
    return Model((Atom(0, point(center), radius),), F(0), hull, '0' * 64)


def test_area_bounds_enclose_disk_and_get_tighter_under_subdivision():
    model = _model((0, 0, 0), F(1))
    section = _rectangle(0, F(0), F(1), F(1))
    coarse = area_bounds(model, section, depth=4)
    fine = area_bounds(model, section, depth=8)
    # 333/106 < pi < 355/113.
    assert coarse[0] < fine[0] < 4 - F(355, 113)
    assert 4 - F(333, 106) < fine[1] < coarse[1]


def test_area_bounds_handle_contact_and_an_off_plane_expanded_ball():
    section = _rectangle(0, F(0), F(1), F(1))
    tangency = _model((1, 0, 0), F(1))
    assert area_bounds(tangency, section, depth=3) == (F(4), F(4))
    covered = _model((1, 0, 0), F(2))
    assert area_bounds(covered, section, depth=3) == (F(0), F(0))
    offset = _model((F(3, 4), 0, 0), F(5, 4))
    assert area_bounds(offset, section, depth=6) == area_bounds(
        _model((0, 0, 0), F(1)), section, depth=6
    )


def test_area_rule_skips_enlargement_but_stops_before_a_later_constriction():
    sections = [(F(3), F(4)), (F(9, 10), F(1)), (F(9, 10), F(1)), (F(1, 10), F(1, 5))]
    selected, state, skipped = _pick_boundary(sections)
    assert (selected, state, skipped) == (1, 'area_supported', [0])


def test_area_rule_preserves_uncertainty_and_single_minimum():
    assert _pick_boundary([(F(2), F(3)), (F(1), F(2))]) == (None, 'ambiguous_area', [])
    assert _pick_boundary([(F(1), F(2))]) == (0, 'clearance_only', [])
    assert _pick_boundary([]) == (None, 'no_radius_minimum', [])


def test_reserved_area_transfer_preserves_the_distinct_west_and_east_windows():
    reference_raw = (CASE / 'reference_v1.json.gz').read_bytes()
    reference = json.loads(gzip.decompress(reference_raw))
    predictions_raw = (CASE / 'predictions_v1.json.gz').read_bytes()
    predictions = json.loads(gzip.decompress(predictions_raw))
    assert (
        sha256(reference_raw).hexdigest()
        == 'e6e3b13540104ec43458d41391a679b12d483b19863323b6a97db415bc87976c'
    )
    assert sha256(predictions_raw).hexdigest() == reference['predictions_sha256']
    assert (
        predictions['cases']['asymmetric_necks']['model_sha256']
        == asymmetric_model().digest
    )
    held_out = reference['held_out']
    cases = reference['controls'] | {'held_out': held_out['comparison']}
    errors = {
        f'{name}/{arm}': v['selections']
        for name, row in cases.items()
        for arm, v in row.items()
    }
    assert len(errors) == 20
    assert all(v['area']['error_nm'] == '0' for v in errors.values())
    assert {k for k, v in errors.items() if v['first_radius']['error_nm'] != '0'} == {
        'moved_neck/east',
        'held_out/west',
    }
    assert held_out['qualified_geometry'] and held_out['native_agrees']
    assert held_out['central']['openings'] == held_out['hull']['openings'] == 4
    support = held_out['whole_region_limit']
    assert support['connected_groups'] == [support['selected_regions']]
    assert len(support['selected_regions']) == 26
    assert support['minimum_error_nm3'] == ['0', '1/1000000000000000']
