"""Freeze input checks, two opening supports and nonunique route descriptions."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import helical_study as helix
from devtools.reference_validator.model import HullDomain


def test_original_helix_hull_and_two_probe_queries():
    receipt = helix.receipt()
    assert [p['probe_angstroms'] for p in receipt['profiles']] == [1.4, 2.2]
    model = helix.model_for(receipt, receipt['profiles'][0])
    assert isinstance(model.domain, HullDomain)
    assert len(model.atoms) == 384 and len(model.domain.planes) == 244
    assert model.digest == receipt['profiles'][0]['checked_center_hull_model_sha256']


def test_missing_witness_is_a_gap_and_excess_requires_review():
    route: dict = {'trials': {}}
    assert helix.compare(route, F(9)) == 'no_path'
    for value, status in [('8', 'gap'), ('9', 'attained')]:
        route['trials']['widest'] = {'metrics': {'d2_nm2': value}}
        assert helix.compare(route, F(9)) == status
    with pytest.raises(ArithmeticError):
        helix.compare(route, F(8))
