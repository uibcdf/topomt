"""Check the all-atom arguments independently of the DFND classification."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import fold_roof_reference as ref


@pytest.fixture(scope='module')
def controls():
    return ref.reference()['cases']


def test_corner_switches_exhaust_the_line_including_the_interior_minimum(controls):
    corner = controls['folded_corner']
    assert corner['scope'] == 'transverse_width_unresolved'
    assert [row['owner'] for row in corner['spans']] == [175, 171, 203]
    assert corner['interval_counts'] == [1, 2, 1, 0]
    assert [r['upper'] for r in corner['spans'][:-1]] == [
        r['lower'] for r in corner['spans'][1:]
    ]
    anchors = corner['anchors']
    assert len(anchors) == 9
    assert anchors['left']['atoms'] == [171, 175]
    assert anchors['right']['atoms'] == [171, 203]
    assert all(row['escape2'] == row['fit2'] for row in anchors.values())
    cut = (ref.R + F(0.158)) ** 2
    assert F(anchors['dip']['fit2']) < cut < F(anchors['right']['fit2'])
    assert corner['chord']['limit2'] == anchors['dip']['fit2']
    assert F(corner['bypass']['limit2']) > cut


def test_no_straight_escape_even_though_the_saved_detour_attains_fit(controls):
    covered = controls['covered_groove']
    station = covered['anchors']['station']
    opened = controls['open_groove']['anchors']['station']
    assert covered['scope'] == 'point_measurement_only'
    assert station['point_nm'] == opened['point_nm']
    assert F(covered['screen']['margin2']) > 0
    assert F(covered['screen']['minimum_z_nm']) > F(station['point_nm'][2])
    assert F(covered['vertical']['limit2']) < ref.R**2
    assert station['fit2'] == station['escape2']
    assert opened['fit2'] == opened['escape2']
    assert F(station['fit2']) < (ref.R + F(0.144)) ** 2 < F(opened['fit2'])


def test_screen_rejects_a_missing_site_and_an_underpowered_probe(controls):
    model = ref.models()['covered_groove']
    p = tuple(map(F, controls['covered_groove']['anchors']['station']['point_nm']))
    with pytest.raises(ValueError):
        ref.screen(
            replace(model, atoms=tuple(a for a in model.atoms if a.source_id != 249)), p
        )
    with pytest.raises(ValueError):
        ref.screen(replace(model, probe=F(0)), p)


def test_normal_certificate_rejects_an_exit_tilted_along_the_line():
    a, b = (F(0),) * 3, (F(1), F(0), F(0))
    with pytest.raises(ValueError, match='perpendicular'):
        ref.certify_span(ref.models()['folded_corner'], a, b, (F(1), F(0), F(1)))
