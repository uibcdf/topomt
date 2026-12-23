"""Build the experimental DFND clipper from the pinned T-Rux Rust source."""

import argparse
import json
import os
import platform
import shutil
import subprocess
import sys
import tarfile
from hashlib import file_digest
from importlib.machinery import EXTENSION_SUFFIXES
from pathlib import Path
from tempfile import TemporaryDirectory

TRUX_REVISION = '0aedd05523335c363de59487d4071b73d0fd744c'
CLIPPER = Path(__file__).with_name('rust_clipping')
EXPERIMENT = Path(__file__).with_name('trux_exact_clipper')


def _sha256(path: Path) -> str:
    with path.open('rb') as stream:
        return file_digest(stream, 'sha256').hexdigest()


def _archive_trux(repository: Path, directory: Path) -> None:
    archive = directory / 'trux.tar'
    try:
        subprocess.run(
            [
                'git',
                '-C',
                str(repository),
                'archive',
                '--format=tar',
                f'--output={archive}',
                TRUX_REVISION,
            ],
            check=True,
            capture_output=True,
            text=True,
        )
    except subprocess.CalledProcessError as error:
        raise ValueError(
            f'Cannot read pinned T-Rux commit {TRUX_REVISION} from {repository}. '
            f'{error.stderr.strip()}'
        ) from error
    source = directory / 'trux'
    source.mkdir()
    with tarfile.open(archive) as snapshot:
        snapshot.extractall(source, filter='data')


def _library(messages: str) -> Path:
    libraries: set[Path] = set()
    for line in messages.splitlines():
        message = json.loads(line)
        if (
            message.get('reason') == 'compiler-artifact'
            and message['target']['name'] == '_dfn_clip'
            and 'cdylib' in message['target']['crate_types']
        ):
            libraries.update(
                Path(path)
                for path in message['filenames']
                if Path(path).suffix in {'.so', '.dylib', '.dll'}
            )
    if len(libraries) != 1:
        raise RuntimeError('Cargo did not report a unique DFND shared library')
    return libraries.pop()


def build(repository: Path, output: Path) -> Path:
    """Build offline from a Git object, then publish the binary and its receipt."""
    output = output.absolute()
    if output.exists() or output.is_symlink():
        raise FileExistsError(f'Choose a fresh output directory: {output}')

    with TemporaryDirectory(prefix='.topomt-trux-build-', dir=output.parent) as scratch:
        directory = Path(scratch)
        _archive_trux(repository.resolve(), directory)
        receiver = directory / 'receiver'
        shutil.copytree(CLIPPER / 'src', receiver / 'src')
        patch = EXPERIMENT / 'receiver.patch'
        shutil.copyfile(EXPERIMENT / 'Cargo.lock', receiver / 'Cargo.lock')
        manifest = receiver / 'Cargo.toml'
        declaration = CLIPPER.joinpath('Cargo.toml').read_text()
        manifest.write_text(
            declaration.replace(
                '[dependencies]', '[dependencies]\nt-rux = { path = "../trux" }', 1
            )
        )
        subprocess.run(
            ['git', 'apply', '--whitespace=error', str(patch)],
            cwd=receiver,
            # Apply to the copied sources even when the user puts the build
            # directory inside a checkout.
            env=os.environ | {'GIT_CEILING_DIRECTORIES': str(directory)},
            check=True,
        )
        compiled = subprocess.run(
            [
                'cargo',
                'build',
                '--locked',
                '--offline',
                '--release',
                '--jobs',
                '1',
                '--manifest-path',
                str(manifest),
                '--target-dir',
                str(directory / 'target'),
                '--features',
                'extension-module,abi3-py311',
                '--message-format=json-render-diagnostics',
            ],
            cwd=receiver,
            env=os.environ | {'PYO3_PYTHON': sys.executable},
            stdout=subprocess.PIPE,
            text=True,
            check=True,
        )
        staged = directory / 'artifact'
        staged.mkdir()
        library = staged / ('_dfn_clip' + EXTENSION_SUFFIXES[-1])
        shutil.copyfile(_library(compiled.stdout), library)
        inputs = sorted((receiver / 'src').glob('*.rs'))
        receipt = {
            'schema': 'topomt.benchlab.trux-clipper-build/1',
            'trux_revision': TRUX_REVISION,
            'library': library.name,
            'library_sha256': _sha256(library),
            'patch_sha256': _sha256(patch),
            'receiver_sources': {
                str(path.relative_to(receiver)): _sha256(path) for path in inputs
            },
            'cargo_manifest_sha256': _sha256(manifest),
            'cargo_lock_sha256': _sha256(receiver / 'Cargo.lock'),
            'cargo': subprocess.run(
                ['cargo', '--version'], check=True, capture_output=True, text=True
            ).stdout.strip(),
            'rustc': subprocess.run(
                ['rustc', '--version'], check=True, capture_output=True, text=True
            ).stdout.strip(),
            'python': platform.python_version(),
            'platform': platform.platform(),
        }
        (staged / 'build.json').write_text(
            json.dumps(receipt, indent=2, sort_keys=True) + '\n'
        )
        # Reserve the destination only after a successful build, without replacing
        # an existing artifact or leaving a partially copied binary.
        output.mkdir()
        try:
            staged.replace(output)
        except OSError:
            output.rmdir()
            raise
    return output / 'build.json'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        'repository', type=Path, help='Local Git repository containing the T-Rux pin'
    )
    parser.add_argument(
        'output', type=Path, help='Fresh directory for the library and build receipt'
    )
    args = parser.parse_args()
    try:
        print(build(args.repository, args.output))
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(1, f'{error}\n')
