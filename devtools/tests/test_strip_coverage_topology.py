"""Check the sheet reduction and preservation of the roof and end positions."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import strip_coverage_topology as topology
from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.asymmetric_chamber import _read
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.verify.geometry import point_is_free


@pytest.mark.parametrize(
    'case,count', [('wide', 183), ('narrow', 145), ('compact', 57)]
)
def test_reduction_keeps_the_roof_and_only_the_nearest_faces_of_the_five_sheets(
    case, count
):
    full, bank, _ = controls.fixture(case)
    small = topology.reduce_model(case, full)
    p = controls.PITCH
    end = 2 if case == 'compact' else 6
    assert len(small.atoms) == count
    assert set(a.source_id for a in small.atoms) <= set(a.source_id for a in full.atoms)
    assert isinstance(small.domain, Box) and isinstance(full.domain, Box)
    assert small.domain.upper[2] == full.domain.upper[2]
    # All extra faces in the validator box must lie under complete sheets.
    for x, y, z in (
        (end - F(3, 4), F(1, 2), F(7, 2)),
        (F(1, 2), bank - F(3, 4), F(7, 2)),
        (F(1, 2), F(1, 2), F(7, 4)),
    ):
        pt = point([v * p for v in (x, y, z)])
        assert not point_is_free(small, pt)
        assert not point_is_free(full, pt)
    for sign in (-1, 1):
        pt = point((sign * (end - 1) * p, p / 2, 5 * p))
        assert point_is_free(small, pt) and point_is_free(full, pt)
    with pytest.raises(ValueError):
        topology.reduce_model(case, replace(full, atoms=full.atoms[:-1]))


def test_verified_regions_and_patches_cover_the_original_end_witnesses():
    checks = {
        'wide': 'b85ce71a266bb5a94a6d59355d1f9c3d6543f437fea41d4fa2a6dfdf67d91da0',
        'narrow': '6b9c17441f27b91d92a32632a007051067713c7fa666cc0a4c84e551c66472b7',
        'compact': 'e1e4b1a2d88c2c8fc52ced194c44002c5e84c550adb360f3ff2ca68c780af410',
    }
    for case, digest in checks.items():
        root = topology.ref.ROOT
        checked = _read(root / f'strip_topology_{case}_v1.json.gz', digest)
        assert checked['case'] == case
        assert checked['replay_sha256'] == topology.replay.REPLAYS[case]
        observed = _read(
            root / f'strip_coverage_{case}_v1.json.gz', checked['replay_sha256']
        )
        for receipt, row, probe in zip(
            checked['cuts'], observed['cuts'], controls.PROBES, strict=True
        ):
            full = replace(controls.fixture(case)[0], probe=probe)
            assert full.digest == receipt['model_sha256'] == row['model_sha256']
            assert topology.reduce_model(case, full).digest == receipt['reduced_sha256']
            (region,) = receipt['assignment'].values()
            assert region['feature_id'] == row['parent']
            assert list(region['mouths'].values()) == [row['mouth']]
