"""Check fit, direct motion and the best exit independently of the strict graph."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import shape_escape_reference as ref
from devtools.benchlab import wet_morphology_controls as controls
from devtools.reference_validator.model import point


def test_shallow_gap_and_deep_stations_require_different_escape_arguments():
    from devtools.benchlab.asymmetric_chamber import _read

    data = _read(
        ref.ROOT / 'shape_escape_reference_v1.json.gz',
        'e9d1568ac36dd81b632c61961824a44bc088d1d76e280443384029605db124fc',
    )
    assert ref.reference() == data
    rows = data['cases']
    stepped = rows['stepped_floor']
    anchors = stepped['anchors']
    assert anchors['shallow']['fit2'] == anchors['shallow']['escape2']
    assert anchors['gap']['fit2'] == anchors['gap']['escape2']
    for name in ('shallow', 'gap', 'column'):
        row = anchors[name]
        assert F(row['vertical2']) < F(row['escape2']) == F(row['fit2'])
    for name in ('mid-1', 'mid-2', 'mid-3', 'mid-4'):
        row = anchors[name]
        assert F(row['vertical2']) == F(row['escape2']) < F(row['fit2'])
        assert ref.access(row, F(0.455)) == 'open'
        assert ref.access(row, F(0.458)) == 'enclosed'
        assert ref.access(row, F(0.4625)) == 'excluded'
    deep = stepped['strips']['center']
    other = rows['transition']['strips']['center']
    for field in ('possible_length_nm', 'enclosed_length_nm'):
        assert deep[field] == other[field]
    assert float(F(deep['possible_length_nm'][0])) * 10 == pytest.approx(1.32458054)
    assert float(F(deep['enclosed_length_nm'][0])) * 10 == pytest.approx(0.69058003)
    assert stepped['strips']['shallow']['possible_length_nm'] == ['0', '0']
    assert [s['shape'] for s in deep['support']] == [None, 'cleft_candidate']
    assert [s['shape'] for s in other['support']] == [None]


def test_the_predicted_windows_have_distinct_interiors_and_excluded_flanks():
    for case in ('stepped_floor', 'transition'):
        model, _, _ = controls.fixture(case)
        for i in range(4):
            x = ref.P * (i + F(1, 2))
            for k in (-15, -5, 0, 5, 15):
                p = point((x + F(k, 1000), 0, ref.H - ref.D))
                r2 = (ref.R + ref.TEST) ** 2
                free = all(ref._squared(p, a.center) > r2 for a in model.atoms)
                assert free == (abs(k) < 15)
    assert (ref.R + F(0.455)) ** 2 < ref.GATE2 < (ref.R + ref.TEST) ** 2


def test_missing_bank_and_obstructed_strip_cannot_inherit_the_certificate():
    model, _, _ = controls.fixture('stepped_floor')
    wall = point((ref.P, 2 * ref.P, 2 * ref.P))
    reduced = replace(model, atoms=tuple(a for a in model.atoms if a.center != wall))
    with pytest.raises(ValueError, match='bank'):
        ref.certify(reduced)
    blocked = replace(model.atoms[0], center=point((ref.P, 0, 4 * ref.P)))
    with pytest.raises(ValueError, match='clearance'):
        ref.certify(
            replace(model, atoms=(*model.atoms, replace(blocked, source_id=99999)))
        )


def test_contact_closes_the_exit_and_contact_at_the_anchor_excludes_it():
    row = dict(escape2='1/4', fit2='9/16')
    assert ref.access(row, F(1, 2) - ref.R) == 'enclosed'
    assert ref.access(row, F(3, 4) - ref.R) == 'excluded'


@pytest.mark.parametrize('name', ['stepped_floor', 'transition'])
def test_surviving_cell_centers_include_all_off_course_voids(name):
    source, _, _ = controls.fixture(name)
    expected = (
        [(i, 4) for i in range(-4, 4)]
        if name == 'transition'
        else [(i, 4) for i in range(4)] + [(i, 3) for i in range(1, 4)]
    )
    centers = {
        point(((i + F(1, 2)) * ref.P, 0, (k + F(1, 2)) * ref.P)) for i, k in expected
    }
    assert set(ref.void_centers(source, ref.TEST)) == centers
    assert set(ref.void_centers(source, F(0.4625))) == centers
    assert ref.void_centers(source, F(0.475)) == []
    with pytest.raises(ValueError, match='radius'):
        ref.void_centers(source, F(0.455))
