"""Check the offline provider review against the original records."""

import socket
import subprocess

import pytest

from devtools import provider_observations as study
from topomt._private.arg_digestion.provider_dispatch import DEFAULT_BACKENDS


def test_review_uses_saved_evidence_and_preserves_distinct_supports(monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail('The review must work without engines and network access')

    monkeypatch.setattr(socket.socket, 'connect', forbidden)
    monkeypatch.setattr(subprocess, 'Popen', forbidden)
    summaries = {}
    for output in study._examples():
        name = output.run.provider
        assert name not in summaries
        summary = study._describe(output)
        assert sum(row['count'] for row in summary.values()) == len(output.records)
        summaries[name] = summary
        if name == 'pocketeer':
            identity = study._identity(output)
            assert identity['backend'] == 'library'
            assert identity['version'] == '0.3.0'
            assert identity['distribution_version'] == '0.4.0'
            assert identity['api_sha256'] == (
                '60cda1e9f6679aaf72845034b40f48db18f085d1b97fa9b61068294f4db8c631'
            )
        elif name == 'pisa':
            (pair,) = output.interfaces
            sides = [
                side['buried_surface_area']['value']
                for side in pair.fields['participants']
            ]
            assert sides == pytest.approx([112.64357282, 138.82050149])
            assert pair.measurements['interface_area'].original_value == pytest.approx(
                sum(sides) / 2, abs=1e-8
            )
        elif name == 'mole':
            layers = output.channels[0].fields['original']['Layers']['LayersInfo']
            assert layers and all('Polarity' in layer['Properties'] for layer in layers)

    assert set(summaries) == set(DEFAULT_BACKENDS)
    assert sum(row['count'] for s in summaries.values() for row in s.values()) == 235
    assert {
        name
        for name, kinds in summaries.items()
        if any(row['with_source_indices'] for row in kinds.values())
    } == {'fpocket', 'pocketeer', 'alphaspace2', 'pycasta', 'castp', 'pisa'}
    assert summaries['fpocket']['pocket']['with_source_indices'] == 23
    assert 'proportion_polar_atoms' in summaries['fpocket']['pocket']['measurements']
    assert summaries['pocketeer']['pocket']['atom_roles'] == ['pocket_residue_atoms']
    assert summaries['p2rank']['site']['with_source_indices'] == 0
    assert summaries['p2rank']['site']['geometries'] == ['predicted_center']
    assert summaries['pisa']['interface']['atom_roles'] == ['reported_contact_atoms']
    assert summaries['castp']['mouth_aggregate']['count'] == 22
    assert summaries['mole']['channel']['count'] == 2
    assert summaries['mole']['cavity']['count'] == 13
    assert summaries['povme']['region']['count'] == 1
