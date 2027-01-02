import json
from fractions import Fraction

import pytest

from devtools.benchlab import provider_molecular_panel as panel
from devtools.reference_validator.model import Box, Model, point


def test_source_serial_is_not_the_atom_index_and_ambiguity_is_rejected():
    row = 'ATOM     50  CA  ALA A   1       1.000   0.000   0.000'
    other = row.replace('   50', '   70').replace('   1 ', '   2 ')
    assert panel.atom_axis(f'HEADER\n{row}\nTER\n{other}\nEND\n'.encode()) == [
        row,
        other,
    ]
    with pytest.raises(ValueError, match='serial'):
        panel.atom_axis(f'{row}\n{row}\n'.encode())


def test_validator_requires_geometric_containment_and_fit_against_other_atoms():
    model = Model.from_spheres(
        [[0, 0, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2], [1, 0, 0]],
        [Fraction(1, 10)] * 4 + [Fraction(1, 2)],
        Fraction(1, 10),
        domain=Box(point([0, 0, 0]), point([2, 2, 2])),
    )
    tetrahedron = (0, 1, 2, 3)
    assert panel.carrier_witness(model, tetrahedron, point([1, 0, 0])) is None
    assert panel.carrier_witness(model, tetrahedron, point([2, 2, 2])) is None
    check = panel.carrier_witness(model, tetrahedron, point([Fraction(1, 2)] * 3))
    assert check['fit'] == 'free'
    assert check['limit_A'][0] > 1.0


def _receipt(case):
    path = panel.MOLECULAR / case / 'provider_panel_v1.json'
    return json.loads(path.read_bytes())


def test_the_same_probe_locates_fpocket_samples_in_the_streptavidin_pocket():
    receipt = _receipt('1stp')
    samples = [
        sample
        for row in receipt['fpocket']['rows']
        for sample in row['sampled_centers']
    ]
    assert len(samples) == 3
    assert {(sample['feature_id'], sample['fit']) for sample in samples} == {
        ('POC-1', 'free')
    }


def test_trypsin_receipt_separates_inner_mouths_hull_exits_and_unbound_labels():
    receipt = _receipt('3ptb')
    for method in ('castp3', 'castpfold'):
        rows = receipt['original_castp'][method]
        assert rows['status'] == 'original_labels_only'
        assert all(row['atom_indices'] is None for row in rows['rows'])
    (different,) = [
        row for row in receipt['certificates'] if row['comparison'] == 'different_count'
    ]
    assert different['reported_mouths'] == 1
    assert different['dfnd_openings'] == 2
    assert different['status'] == 'certified_point'
    (mouth,) = different['original_mouth_samples']
    samples = [point for row in mouth['sampled'] for point in row['points']]
    assert len(samples) == 3
    assert {point['hull'] for point in samples} == {'interior'}
    for opening in different['hull_openings']:
        assert opening['outward_ray']['clearance']['limit_A'][0] > 1.4
        assert opening['direct_exit'] is None
    assert different['detour_exit'] is None
