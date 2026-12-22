"""Check exact proof boundaries for a selected window's probe body."""

import gzip
import json
from fractions import Fraction as F

import pytest

from devtools.benchlab import local_exit_reference as local
from devtools.benchlab.slab_probe_body import _dry_certificate
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify.geometry import _squared, volume


def test_dry_witness_certifies_positive_volume_inside_one_probe_and_carrier():
    vertices = tuple(map(point, ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))))
    center = point((F(1, 8), F(1, 8), F(1, 8)))
    interior = point((F(1, 4), F(1, 8), F(1, 8)))
    radius = F(1, 4)
    tetra, lower = _dry_certificate(vertices, center, interior, radius)
    assert lower == volume(Tetrahedron(tetra)) > 0
    for p in tetra:
        assert min(p) > 0 and sum(p) < 1
        assert _squared(center, p) < radius**2


def test_dry_witness_requires_strict_placement_on_both_supports():
    vertices = tuple(map(point, ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))))
    center = point((F(1, 8), F(1, 8), F(1, 8)))
    for invalid in ((F(1, 4), F(1, 4), 0), (F(3, 8), F(1, 8), F(1, 8))):
        with pytest.raises(ArithmeticError, match='strict dry placement'):
            _dry_certificate(vertices, center, point(invalid), F(1, 4))


def test_exact_dry_volume_certificate_keeps_large_center_denominators_out_of_the_bound():
    vertices = tuple(map(point, ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))))
    center = point((F(1, 8) + F(1, 1 << 20_000), F(1, 8), F(1, 8)))
    interior = point((F(1, 4), F(1, 8), F(1, 8)))
    tetra, lower = _dry_certificate(vertices, center, interior, F(1, 4))
    assert lower == volume(Tetrahedron(tetra)) > 0
    assert lower.denominator.bit_length() < 50


def test_frozen_body_receipt_keeps_support_contact_and_shore_reach_distinct():
    path = local.ARTIFACTS / 'slab_probe_body_v1.json.gz'
    cases = json.loads(gzip.decompress(path.read_bytes()))['cases']
    tube, cross = cases[local.TUBE], cases['crossing_wide']
    assert (
        len(set(map(int, tube['atoms'])) - set(tube['support']['atom_indices'])) == 14
    )
    assert (
        len(set(cross['support']['atom_indices']) - set(map(int, cross['atoms']))) == 5
    )
    for row in (tube, cross):
        reached = [s for s in row['shores'].values() if s['status'] == 'reached']
        assert any(
            not s['incident_in_slab'] and s['past_beach_beyond_caps'] for s in reached
        )
        certified = {
            dry: F(c['lower_nm3']) for dry, c in row['dry_certificates'].items()
        }
        assert len(certified) == 13 and min(certified.values()) > 0
        assert sum(certified.values()) == F(row['past_beach_lower_nm3'])
