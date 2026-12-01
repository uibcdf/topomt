"""The packaged study systems can be used outside a checkout."""

import hashlib
from pathlib import Path

import pytest

import topomt as tpm
from devtools.benchlab.study_bundle import verify_preserved_artifacts

ROOT = Path(__file__).resolve().parents[1]
LEGACY_PATH = Path(
    'docs/content/benchlab/synthetic/regular_tetrahedron/'
    'artifacts/regular_tetrahedron_v1/input_atom.pdb'
)
SHA256 = '17eeb38f00de48c0db1d2ae0e28027f96f8b4f12da120e1e3b3a1c54683a841d'


def test_regular_tetrahedron_uses_a_bundled_pdb(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    files = tpm.systems['regular_tetrahedron']
    assert isinstance(files, dict)
    source = files['regular_tetrahedron.pdb']
    assert source.name == 'regular_tetrahedron.pdb'
    assert source.is_relative_to(Path(tpm.__file__).parent / 'data/systems')
    assert hashlib.sha256(source.read_bytes()).hexdigest() == SHA256
    assert tpm.systems.info['regular_tetrahedron']['provenance']
    assert not (ROOT / LEGACY_PATH).exists()


@pytest.mark.parametrize('base', [ROOT, (ROOT / LEGACY_PATH).parents[2]])
def test_preserved_protocols_resolve_the_moved_pdb_and_check_its_digest(base):
    name = (ROOT / LEGACY_PATH).relative_to(base).as_posix()
    assert verify_preserved_artifacts(base, {name: SHA256}) == 1
    with pytest.raises(ValueError, match='Frozen evidence differs'):
        verify_preserved_artifacts(base, {name: '0' * 64})
