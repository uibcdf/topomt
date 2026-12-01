"""Independent references and reviewed outputs for the split tetrahedron study."""

import hashlib
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pytest
from pyunitwizard import QuantityRecord

import topomt as tpm
from topomt import pyunitwizard as puw

CASE = (
    Path(__file__).resolve().parents[1]
    / 'docs/content/benchlab/synthetic/regular_tetrahedron'
)
STUDY = CASE / 'artifacts/native_study_v1'
INPUT = CASE / 'artifacts/regular_tetrahedron_v1/input.json'
SHARED_PDB = tpm.systems['regular_tetrahedron']['regular_tetrahedron.pdb']


def _pdb_coordinates():
    return np.array(
        [
            [float(line[start : start + 8]) for start in (30, 38, 46)]
            for line in SHARED_PDB.read_text().splitlines()
            if line.startswith('ATOM  ')
        ]
    )


def _scalar(record: dict, field: str, unit: str) -> float:
    quantity = QuantityRecord.from_dict(record).to_quantity(field=field, unit=unit)
    return float(puw.get_value(quantity, to_unit=unit))


def _execute_system_view(monkeypatch):
    pytest.importorskip('matplotlib')
    ipython_display = pytest.importorskip('IPython.display')
    notebook = json.loads((CASE / 'system.ipynb').read_text())
    cells = [cell for cell in notebook['cells'] if cell['cell_type'] == 'code']
    displayed = []
    monkeypatch.chdir(CASE)
    monkeypatch.syspath_prepend(str(CASE))
    monkeypatch.setattr(ipython_display, 'display', displayed.append)
    namespace = {}
    for cell in cells[:2]:
        exec(''.join(cell['source']), namespace)
    return namespace, displayed


@pytest.mark.parametrize('length_unit', ['nm', 'pm'])
def test_interactive_system_view_uses_the_original_provider_pdb(
    monkeypatch, length_unit
):
    pytest.importorskip('molsysviewer')
    coordinates = _pdb_coordinates()
    with puw.context(standard_units=[length_unit, 'ps', 'radians']):
        namespace, displayed = _execute_system_view(monkeypatch)
        view = namespace['view']
        try:
            assert displayed[-1] is view.widget
            received = puw.get_value(view.get_coordinates(), to_unit='angstroms')
            np.testing.assert_allclose(received[0], coordinates, rtol=0, atol=1e-14)

            shapes = {row['options']['tag']: row for row in view.shapes.records()}
            for name, coordinate in zip('ABCD', coordinates, strict=True):
                ball = shapes[f'ball-{name}']
                assert ball['op'] == 'add_sphere'
                assert ball['options']['radius'] == pytest.approx(1.7)
                assert ball['options']['center'] == pytest.approx(coordinate)

            edges = shapes['tetrahedron-edges']['options']['atom_pairs']
            assert {tuple(pair) for pair in edges} == set(combinations(range(4), 2))
            assert shapes['cell-center']['options']['center'] == pytest.approx([0] * 3)
            for face in combinations(range(4), 3):
                name = ''.join('ABCD'[index] for index in face)
                expected = np.asarray(coordinates)[list(face)].mean(axis=0)
                assert shapes[f'face-center-{name}']['options']['center'] == (
                    pytest.approx(expected)
                )
        finally:
            view.close()


def test_system_view_draws_the_same_pdb_without_molsysviewer(monkeypatch):
    monkeypatch.setitem(sys.modules, 'molsysviewer', None)
    namespace, displayed = _execute_system_view(monkeypatch)
    np.testing.assert_allclose(
        namespace['coords'], _pdb_coordinates(), rtol=0, atol=1e-14
    )
    assert displayed[-1].data.startswith(b'\x89PNG\r\n\x1a\n')


def test_public_topography_receives_the_original_provider_pdb(monkeypatch):
    monkeypatch.syspath_prepend(str(CASE))
    from tetrahedron_study import load_input, receive_public

    system, coordinates, radii = load_input()
    np.testing.assert_allclose(coordinates, _pdb_coordinates(), rtol=0, atol=1e-14)
    assert radii == pytest.approx([1.7] * 4)
    for probe, feature_types, patches in [
        (1.2, ['Percolating'], 4),
        (1.4, ['Void'], 0),
        (1.7, [], 0),
    ]:
        topo = receive_public(system, probe)
        received = puw.get_value(topo.input_context.coordinates, to_unit='angstroms')
        np.testing.assert_allclose(received, coordinates, rtol=0, atol=1e-14)
        assert [type(feature).__name__ for feature in topo.values()] == feature_types
        assert topo.dfnd.raw['boundary_connectivity']['n_patches'] == patches


def test_system_study_freezes_independent_expectations_for_the_same_input():
    reference = json.loads((STUDY / 'system_reference.json').read_text())
    fixture = json.loads(INPUT.read_text())
    assert reference['input_sha256'] == hashlib.sha256(INPUT.read_bytes()).hexdigest()
    edge = _scalar(fixture['edge'], 'edge', 'angstroms')
    expected_residence = edge * np.sqrt(6) / 4 - 1.7
    expected_gate = edge / np.sqrt(3) - 1.7
    expected_volume = edge**3 / (6 * np.sqrt(2))
    for field, expected, unit in [
        ('residence_clearance', expected_residence, 'angstroms'),
        ('face_clearance', expected_gate, 'angstroms'),
        ('cell_hull_volume', expected_volume, 'angstroms**3'),
    ]:
        assert _scalar(reference['reference'][field], field, unit) == pytest.approx(
            expected, rel=1e-12, abs=1e-12
        )
    assert reference['reference_checks'] == 'passed'
    for experiment, probe in zip(
        reference['experiments'], [1.2, 1.4, 1.7], strict=True
    ):
        assert _scalar(experiment['probe_radius'], 'probe_radius', 'angstroms') == probe
        assert experiment['resident'] == (probe < expected_residence)
        assert experiment['permeable_faces'] == (4 if probe < expected_gate else 0)


def test_native_study_matches_reference_and_exposes_reporting_filters():
    reference_bytes = (STUDY / 'system_reference.json').read_bytes()
    reference = json.loads(reference_bytes)
    report = json.loads((STUDY / 'dfnd_observations.json').read_text())
    assert report['reference_sha256'] == hashlib.sha256(reference_bytes).hexdigest()
    assert report['input_sha256'] == reference['input_sha256']
    assert report['reference_checks'] == 'passed'
    assert len(report['sweep']) == 81
    for observed, expected, family, links in zip(
        report['anchors'],
        reference['experiments'],
        ['percolating', 'void', 'non_resident'],
        [1, 0, 0],
        strict=True,
    ):
        assert observed['resident'] == expected['resident']
        assert observed['permeable_faces'] == expected['permeable_faces']
        assert observed['family'] == family
        assert observed['external_links'] == links
        assert observed['raw_component_count'] == int(expected['resident'])
        assert sum(observed['reported_counts'].values()) == int(expected['resident'])
    control = report['reporting_control']
    assert control['min_size'] == 2
    assert control['raw_component_count'] == 1
    assert control['reported_component_count'] == 0
    assert control['geometry_unchanged']
    assert 'provider_comparisons' not in report
