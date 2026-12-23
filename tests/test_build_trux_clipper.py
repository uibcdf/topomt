"""Test the developer build without compiling Rust or contacting Forgejo."""

import json
import subprocess
import tomllib
from hashlib import sha256
from pathlib import Path

import pytest

from devtools.benchlab import build_trux_clipper


@pytest.fixture
def trux_source(tmp_path, monkeypatch):
    source = tmp_path / 'source'
    source.mkdir()
    subprocess.run(['git', 'init', '-q', '--template='], cwd=source, check=True)
    marker = source / 'marker'
    marker.write_text('pinned source')
    subprocess.run(['git', 'add', 'marker'], cwd=source, check=True)
    subprocess.run(
        [
            'git',
            '-c',
            'user.name=TopoMT test',
            '-c',
            'user.email=test@example.org',
            '-c',
            'commit.gpgsign=false',
            'commit',
            '-qm',
            'Pin test source',
        ],
        cwd=source,
        check=True,
    )
    revision = subprocess.check_output(
        ['git', 'rev-parse', 'HEAD'], cwd=source, text=True
    ).strip()
    monkeypatch.setattr(build_trux_clipper, 'TRUX_REVISION', revision)
    marker.write_text('uncommitted checkout edit')
    return source, revision


def test_build_links_pinned_archive_and_publishes_only_the_receipt_and_binary(
    trux_source, monkeypatch
):
    source, revision = trux_source
    output = source / 'build'
    run = subprocess.run
    built = []

    def simulate_cargo(command, **kwargs):
        if command[:2] == ['cargo', 'build']:
            built.append(command)
            manifest = Path(command[command.index('--manifest-path') + 1])
            assert (
                manifest.parent.parent / 'trux' / 'marker'
            ).read_text() == 'pinned source'
            assert 't-rux = { path = "../trux" }' in manifest.read_text()
            assert (
                't_rux::normalize_homogeneous'
                in (manifest.parent / 'src/lib.rs').read_text()
            )
            assert 'LatticeBoxIndex' in (manifest.parent / 'src/atlas.rs').read_text()
            assert '--locked' in command and '--offline' in command
            assert command[command.index('--jobs') + 1] == '1'
            artifact = manifest.parent.parent / 'lib_dfn_clip.so'
            artifact.write_bytes(b'example validated library artifact')
            messages = [
                {'reason': 'build-script-executed'},
                {
                    'reason': 'compiler-artifact',
                    'target': {'name': '_dfn_clip', 'crate_types': ['cdylib', 'rlib']},
                    'filenames': [str(artifact.with_suffix('.rlib')), str(artifact)],
                },
            ]
            return subprocess.CompletedProcess(
                command, 0, stdout='\n'.join(map(json.dumps, messages))
            )
        if command[0] in ('cargo', 'rustc'):
            return subprocess.CompletedProcess(command, 0, stdout='test tool version\n')
        return run(command, **kwargs)

    monkeypatch.setattr(build_trux_clipper.subprocess, 'run', simulate_cargo)
    manifest = build_trux_clipper.build(source, output)
    receipt = json.loads((output / 'build.json').read_text())
    library = output / receipt['library']
    assert manifest == output / 'build.json'
    assert receipt['trux_revision'] == revision
    assert receipt['library_sha256'] == sha256(library.read_bytes()).hexdigest()
    assert set(output.iterdir()) == {manifest, library}
    assert (source / 'marker').read_text() == 'uncommitted checkout edit'
    assert len(built) == 1


def test_build_leaves_no_artifacts_when_source_pin_is_unavailable(
    tmp_path, trux_source, monkeypatch
):
    source, _ = trux_source
    output = tmp_path / 'build'
    monkeypatch.setattr(build_trux_clipper, 'TRUX_REVISION', '0' * 40)
    with pytest.raises(ValueError, match='pinned T-Rux commit'):
        build_trux_clipper.build(source, output)
    assert set(tmp_path.iterdir()) == {source}


def test_failed_cargo_build_leaves_no_artifacts(tmp_path, trux_source, monkeypatch):
    source, _ = trux_source
    output = tmp_path / 'build'
    run = subprocess.run

    def fail_cargo(command, **kwargs):
        if command[:2] == ['cargo', 'build']:
            raise subprocess.CalledProcessError(101, command)
        return run(command, **kwargs)

    monkeypatch.setattr(build_trux_clipper.subprocess, 'run', fail_cargo)
    with pytest.raises(subprocess.CalledProcessError, match='101'):
        build_trux_clipper.build(source, output)
    assert set(tmp_path.iterdir()) == {source}


def test_build_protects_existing_output(tmp_path):
    output = tmp_path / 'build'
    output.mkdir()
    marker = output / 'build.json'
    marker.write_text('existing build')
    with pytest.raises(FileExistsError, match='fresh output directory'):
        build_trux_clipper.build(tmp_path / 'unavailable', output)
    assert marker.read_text() == 'existing build'


def test_experimental_lock_preserves_the_standalone_registry_packages():
    standalone, experimental = (
        tomllib.loads((folder / 'Cargo.lock').read_text())['package']
        for folder in (build_trux_clipper.CLIPPER, build_trux_clipper.EXPERIMENT)
    )
    for entry in standalone:
        if 'source' in entry:
            assert entry in experimental
