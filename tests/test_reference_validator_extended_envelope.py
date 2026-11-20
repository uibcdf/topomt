"""A larger finite work envelope preserves exact proofs and hard rejection."""

import json
from itertools import product
from pathlib import Path
from zipfile import ZipFile

import pytest

from devtools.reference_validator.center_hull import hull_certificate
from devtools.reference_validator.hull_model import CenterSource, HullLimits
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.power_contracts import PowerLimits
from devtools.reference_validator.verify import verify
from devtools.reference_validator.verify.center_hull import verify_hull


def test_256_source_rows_keep_all_cells_and_an_independent_exact_exclusion():
    model = Model.from_spheres(
        [(0, 0, 0)] * 256,
        [3] * 256,
        0,
        domain=Box(point((-1, -1, -1)), point((1, 1, 1))),
    )
    proof = topology_certificate(model)
    assert len(proof['cells']) == 256
    checked = verify(model, proof)
    assert checked['n_components'] == 0 and checked['topology_complete']
    assert checked['volume_lower'] == checked['volume_upper'] == ['0', '1']
    with pytest.raises(ValueError, match='atom'):
        topology_certificate(model, limits=PowerLimits(max_atoms=128))
    assert PowerLimits().max_atoms == 256
    assert PowerLimits().max_clip_steps == 131072


def test_256_center_rows_retain_source_identity_in_the_exact_cube_hull():
    vertices = tuple(point(v) for v in product((-1, 1), repeat=3))
    source = CenterSource(vertices * 32, tuple(range(256)), 'a' * 64)
    proof = hull_certificate(source)
    checked = verify_hull(source, proof)
    assert checked['geometric_volume'] == ['8', '1']
    assert len(source.centers) == len(source.source_ids) == 256
    with pytest.raises(ValueError, match='center|source|limit'):
        hull_certificate(source, limits=HullLimits(max_centers=128))


@pytest.mark.parametrize('value', [True, 257, 0])
def test_expansion_remains_bounded_and_rejects_boolean_atom_counts(value):
    with pytest.raises(ValueError):
        PowerLimits(max_atoms=value)
    with pytest.raises(ValueError):
        HullLimits(max_centers=value)


def test_larger_models_cannot_silently_disable_other_work_limits():
    with pytest.raises(ValueError):
        PowerLimits(max_clip_steps=131073)
    with pytest.raises(ValueError):
        PowerLimits(max_support_planes=49)
    with pytest.raises(ValueError):
        HullLimits(max_facets=193)


def test_larger_defaults_preserve_all_legacy_mathematical_receipt_fields():
    archive = (
        Path(__file__).resolve().parents[1]
        / 'devguide/evidence/reference_validator_four_worker_v1/receiving.zip'
    )
    with ZipFile(archive) as saved:
        protocol = json.loads(
            saved.read(
                'devguide/evidence/reference_validator_four_worker_v1/pilot_small/'
                'original/regular_tetrahedron/profile_1/saved_read/protocol.json'
            )
        )
        inputs = {
            k: json.loads(saved.read(v['path'])) for k, v in protocol['inputs'].items()
        }
    checked = verify(Model.from_record(inputs['model']), inputs['certificate'])
    # Only executable/runtime provenance changes; even the recorded work policy
    # remains the original certificate's explicit smaller policy.
    provenance = {'verifier_files_sha256', 'python_version'}
    assert {k: v for k, v in checked.items() if k not in provenance} == {
        k: v for k, v in inputs['reference'].items() if k not in provenance
    }
