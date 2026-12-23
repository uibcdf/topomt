"""Protect matched hulls, exact roof coverage and the under-roof detour."""

import gzip
import json
from fractions import Fraction as F

from devtools.benchlab.partly_covered_groove import (
    CASE,
    PROTOCOL,
    fixture,
    strip_reference,
)
from devtools.reference_validator.power_contracts import domain_planes


def test_partial_roof_keeps_the_hull_and_disallows_any_exit_over_the_left_strip():
    original, covered = fixture()
    assert covered.atoms[:240] == original.atoms
    assert len(covered.atoms) - len(original.atoms) == 12
    assert domain_planes(original) == domain_planes(covered)
    proof = strip_reference(original, covered)
    assert proof['left_roof_stop_nm'] == '-7/20'
    assert proof['volume_nm3'] == '7/250000'
    assert proof['axial_exit_displacement_lower_nm'] == '9/20'
    assert F(proof['roof_margin_nm2']) > 0
    assert F(proof['free_detour_margin_nm2']) > 0
    assert (
        proof['covered_station_fit_clearance_nm']
        == proof['covered_station_detour_clearance_nm']
    )
    lower, upper = map(F, proof['covered_station_fit_clearance_nm'])
    assert F('0.1474') < lower <= upper < F('0.1475')


def test_matched_panel_links_the_same_mouth_while_the_compatibility_name_changes():
    with gzip.open(CASE / 'observations_v1.json.gz', 'rt') as stream:
        receipt = json.load(stream)
    assert receipt['protocol_sha256'] == PROTOCOL
    assert receipt['backends'] == ['python', 'rust']
    models = receipt['models']
    for name, result in models.items():
        for cut in result['cuts']:
            assert (cut['feature'], cut['mouth']) == ('POC-1', 'MOU-1')
            assert {row['access'] for row in cut['locations'].values()} == {'open'}
            assert len({row['component_id'] for row in cut['locations'].values()}) == 1
            primary = cut['local_capacity'][0]
            if name == 'open':
                assert (primary['type'], primary['buriedness']) == ('groove', 6)
            else:
                assert (primary['type'], primary['buriedness']) == ('cleft', 13)
            assert primary['elongation'] > 3.7
        for ancestry in ('regions', 'openings'):
            assert result['lineage'][ancestry]['complete']
            assert len(result['lineage'][ancestry]['links']) == 1

    for original, covered in zip(
        models['open']['cuts'], models['covered']['cuts'], strict=True
    ):
        assert original['probe_nm'] == covered['probe_nm']
        open_areas, roof_areas = (cut['areas_nm2'] for cut in (original, covered))
        roof_total, base_total = (
            F(areas['total'][0]) for areas in (roof_areas, open_areas)
        )
        assert F('0.56') < roof_total / base_total < F('0.58')
        for index in ('-2', '-3'):
            assert F(open_areas['bands']['x'][index][0]) > 0
            assert index not in roof_areas['bands']['x']
