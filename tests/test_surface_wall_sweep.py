"""Discover the first wall pass, retaining exact ties and distinct basins."""

import gzip
import json
from hashlib import sha256

import pytest

from devtools.benchlab import surface_wall_sweep as study
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('case,passes', [('symmetric', 2), ('asymmetric', 1)])
def test_first_wall_join_without_seed_coordinates(case, passes):
    model, _, _ = study.fixture(case)
    rows = [a for a in model.atoms if a.center[2] == 0]
    result = study.detect(model, rows)
    assert result == study.detect(model, rows[::-1])
    expected = study.oracle(case)
    assert result['first_join_height2_nm2'] == expected['first_join_height2_nm2']
    assert [p['xy_nm'] for p in result['passes']] == expected['first_passes_xy_nm']
    assert len(result['passes']) == passes
    assert [b['vertices_xy_nm'] for b in result['selected_basins']] == [
        [p] for p in expected['basins_xy_nm']
    ]
    assert {b['height2_nm2'] for b in result['selected_basins']} == {
        expected['basin_height2_nm2']
    }


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_native_wall_atoms_and_sections_support_the_predictions(backend):
    for name, ref in study.read_reference().items():
        row = study.observe(name, ref, backend=backend)
        assert row['finite_inventory'] == [1, 1]
        assert [cut['patches'] for cut in row['sections']] == ref['patch_counts']
        assert all(binding['regions_by_atom'] for binding in row['pass_support'])


def test_frozen_caps_and_native_wall_results_preserve_the_opening_order():
    reference = study.read_reference()
    for name, expected in reference.items():
        assert study.reference(name) == expected
    raw = (study.base.CASE / 'wall_sweep_observations_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        '8b929cf938d4344b13a9a48b9b28a82e59c93ce60018fb7383a3d351490100bd'
    )
    observations = json.loads(gzip.decompress(raw))
    for name, record in observations.items():
        assert [p['patches'] for p in record['sections']] == reference[name][
            'patch_counts'
        ]
        assert (
            record['prediction']['first_join_height2_nm2']
            == reference[name]['first_join_height2_nm2']
        )
