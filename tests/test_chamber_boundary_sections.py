import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.chamber_boundary_reference import _covered_grid_plane
from devtools.benchlab.chamber_boundary_sections import (
    CASE,
    _minima,
    _rectangle,
    section_fits,
    serial_model,
)
from devtools.reference_validator.model import Atom, Box, Model, point


def test_section_fit_is_strict_at_contact_and_accounts_for_off_plane_atoms():
    domain = Box(point((-1, -1, -1)), point((1, 1, 1)))
    source = Model(
        (Atom(0, point((F(3, 4), 0, 0)), F(1, 2)),), F(1, 2), domain, '0' * 64
    )
    square = _rectangle(0, F(0), F(1, 4), F(1, 2))
    # Farthest corner lies at squared distance 9/16 + 1/16 + 1/4 = 7/8.
    assert not section_fits(source, square)
    assert section_fits(replace(source, probe=F(3, 8)), square)
    unit = _rectangle(0, F(0), F(3, 5), F(4, 5))
    sphere = replace(source, atoms=(Atom(0, point((0, 0, 0)), F(1, 2)),))
    assert not section_fits(sphere, unit)
    assert section_fits(replace(sphere, probe=F(511, 1024)), unit)


def test_section_fit_requires_free_space_after_combining_all_covering_atoms():
    domain = Box(point((-1, -1, -1)), point((1, 1, 1)))
    atoms = tuple(Atom(i, point((0, y, 0)), F(1, 2)) for i, y in enumerate((-1, 1)))
    rectangle = _rectangle(0, F(0), F(1), F(3, 4))
    assert section_fits(Model(atoms, F(1, 2), domain, '0' * 64), rectangle)
    assert not section_fits(Model(atoms, F(3, 4), domain, '0' * 64), rectangle)


def test_proximal_minimum_is_distinct_from_the_global_limit_and_keeps_ties():
    stations = list(map(F, range(7)))
    values = [(F(r), F(r) + F(1, 16)) for r in [7, 4, 6, 2, 6, 3, 6]]
    assert _minima(stations, values) == (stations[1], [stations[3]])
    values[5] = values[3]
    assert _minima(stations, values) == (stations[1], [stations[3], stations[5]])
    assert _minima(stations[:2], values[:2]) == (None, [stations[1]])


def test_reserved_case_only_changes_four_distal_radii():
    from devtools.benchlab.neck_control_predictions import model

    serial = serial_model()
    parent = model('long_arm', float(serial.probe))
    assert serial.domain == parent.domain
    assert len(serial.atoms) == len(parent.atoms) == 108
    changed = []
    for old, new in zip(parent.atoms, serial.atoms, strict=True):
        assert (old.source_id, old.center) == (new.source_id, new.center)
        if old.radius != new.radius:
            assert new.center[0] == F(3, 4)
            assert new.radius == F(9, 64)
            changed.append(new)
    assert len(changed) == 4


def test_grid_coverage_excludes_the_whole_distal_plane_above_contact():
    serial = serial_model()
    assert not _covered_grid_plane(serial, F(3, 4), F(1, 4))
    assert _covered_grid_plane(replace(serial, probe=F(15, 128)), F(3, 4), F(1, 4))


def test_frozen_boundary_comparison_preserves_both_failure_modes():
    predictions = (CASE / 'sections_v1.json.gz').read_bytes()
    raw = (CASE / 'reference_v1.json.gz').read_bytes()
    reference = json.loads(gzip.decompress(raw))
    assert (
        sha256(raw).hexdigest()
        == '9b0384d5c8d8f9f7cedc187924ed865d10145e5e1e7a88844aae508aa9fa14c8'
    )
    assert reference['predictions_sha256'] == sha256(predictions).hexdigest()
    serial = reference['comparison']['serial_necks']['east']
    moved = reference['comparison']['moved_neck']['east']
    assert (serial['proximal_error_nm'], serial['global_error_nm']) == ('0', '1/2')
    assert (moved['proximal_error_nm'], moved['global_error_nm']) == ('-1/4', '0')
    result = reference['held_out']
    assert result['dfnd']['public_families'] == {'channel': 1, 'mouth': 4}
    assert result['central']['regions'] == result['hull']['regions'] == 1
    assert result['central']['openings'] == result['hull']['openings'] == 4
    assert result['proximal_reachable_at_intermediate_probe']
    assert result['complete_distal_plane_covered_at_intermediate_probe']
    support = result['whole_region_limit']
    assert len(support['selected_regions']) == 15
    assert support['connected_groups'] == [support['selected_regions']]
    assert support['minimum_error_nm3'] == ['0', '0']
