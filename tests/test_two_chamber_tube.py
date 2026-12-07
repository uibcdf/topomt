"""Independent and native controls on the two-chamber tube."""

import json
from fractions import Fraction
from itertools import product

import pytest

from devtools.benchlab import two_chamber_tube as study


@pytest.mark.parametrize(
    'probe, regions, mouths, joined',
    [
        (0.285, 2, 0, False),
        (0.278, 2, 2, False),
        (0.220, 2, 2, False),
        (0.215, 1, 2, True),
    ],
)
def test_complete_box_reference_and_analytic_bounds(probe, regions, mouths, joined):
    model = study.reference_model(probe)
    assert (
        model.source_sha256
        == 'c71a5af39ef620bc412a5f1411cba414e9841d29ee64ec10dc85a903918034be'
    )
    assert {a.center for a in model.atoms} == set(
        product(
            (Fraction(-1, 2), 0, Fraction(1, 2)),
            (Fraction(-3, 8), Fraction(3, 8)),
            (Fraction(-3, 8), Fraction(3, 8)),
        )
    )
    s, d = Fraction(3, 8), Fraction(1, 2)
    assert all(
        a.radius == (Fraction(5, 16) if a.center[0] == 0 else Fraction(1, 4))
        for a in model.atoms
    )
    assert set(model.domain.vertices) <= {a.center for a in model.atoms}
    assert (model.probe + Fraction(1, 4)) ** 2 > (d / 2) ** 2 + s**2
    assert ((model.probe + Fraction(5, 16)) ** 2 < 2 * s**2) is joined
    assert ((model.probe + Fraction(1, 4)) ** 2 < 2 * s**2) is bool(mouths)
    ref = study.reference_profile(probe)
    saved = json.loads((study.CASE / 'reference_v1.json').read_text())
    assert saved['input_sha256'] == model.source_sha256
    assert ref == next(p for p in saved['profiles'] if p['probe_radius_nm'] == probe)
    assert (ref['n_regions'], ref['n_openings']) == (regions, mouths)
    assert ref['interior_path'] is joined
    assert ref['axial_segments'] == {
        'left_own_end': bool(mouths),
        'between_chambers': joined,
        'right_own_end': bool(mouths),
    }
    assert set(ref['anchor_regions'].values()) == set(ref['region_openings'])
    for chamber, end in (('left', 'left_end'), ('right', 'right_end')):
        region = ref['anchor_regions'][chamber]
        mouth = ref['mouth_openings'][end]
        if mouths:
            assert mouth in ref['region_openings'][region]
            assert len(ref['region_openings'][region]) == (2 if joined else 1)
        else:
            assert mouth is None and ref['region_openings'][region] == []
    if mouths:
        assert len(set(ref['mouth_openings'].values())) == 2
