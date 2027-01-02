"""Compare original MOLE and checked DFND routes on the frozen lysozyme input."""

import argparse
import json
import os
import re
import subprocess
import xml.etree.ElementTree as ET
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile

import topomt as tpm
from devtools.benchlab.catalog_topology import _received_model
from devtools.benchlab.lysozyme_escape import STUDY, extract_pdb, fixed_points
from devtools.benchlab.shell_reference import bracket
from devtools.benchlab.static_molecular_panel import (
    CASES,
    _capture,
    _position,
    _read_pilot,
    arrays_digest,
    clearance,
)
from devtools.reference_validator.model import point, record_digest
from devtools.reference_validator.verify.geometry import _squared
from topomt import pyunitwizard as puw

VERSION = '2.5.26.10.26'
EXE_HASH = 'fc496182be3a084ee25bbc2b3c8e4b20e0b3b6bbf8bcd15e5ddb386a841e6eef'
CORE_HASH = 'af23a057235e427c5cca22a1b069474031bc8d7fb5c87800c51c966e7cf0a6d9'
SCHEMA = 'topomt.benchlab.lysozyme-mole/1'

ANCHOR_QUERIES = {
    'a-near': (0, 2.0, {}),
    'b-near': (1, 2.0, {}),
    'a-default': (0, 5.0, {}),
    'b-default': (1, 5.0, {}),
    'a-wide': (0, 16.0, {}),
    'b-wide': (1, 16.0, {}),
    'a-shallow': (0, 5.0, {'min_depth': 1, 'min_depth_length': 0.1}),
    'b-shallow': (1, 5.0, {'min_depth': 1, 'min_depth_length': 0.1}),
}
DIRECT_QUERIES = {
    'chord': (1, True, 1.25),
    'network': (1, False, 1.25),
    'to-hull': (2, False, 1.25),
    'network-lower-bottleneck': (1, False, 0.8),
}
ARTIFACTS = (
    'config.xml',
    'data.json',
    'stdout.txt',
    'stderr.txt',
    'paths.xml',
    'tunnels.xml',
    'startpoints.xml',
)


def original_outcome(data: bytes, log: bytes) -> dict:
    """Extract original search outcomes without treating completion as a path."""
    text = log.decode()
    result = json.loads(data)
    complete = (
        text.startswith(f'WebChemistry Tunnels {VERSION},')
        and any(s.startswith('Done in ') for s in text.splitlines())
        and not any(s.strip() in ('Error:', 'Input Errors:') for s in text.splitlines())
        and result['Version'] == VERSION
    )
    if not complete:
        raise ValueError('Expected complete original MOLE output')
    counts = re.findall(r'Reading structure\.\.\. (\d+) atoms', text)
    if counts != ['1001']:
        raise ValueError('Original MOLE did not confirm the 1,001-site input')
    profiles = [
        dict(collection=kind, source_id=row['Id'], samples=row['Profile'])
        for kind, rows in result['Channels'].items()
        if kind in ('Tunnels', 'Paths')
        for row in rows
    ]
    origins = result['Origins']
    return dict(
        found_origin=result['FoundOrigin'],
        user_origins=origins['User']['Points'],
        input_origins=origins['InputOrigins']['Points'],
        endpoint_displacements_A=[
            float(value) for value in re.findall(r'=> Delta = ([\d.]+)ang', text)
        ],
        profiles=profiles,
    )


def _archive_write(path: Path, members: dict[str, bytes]) -> None:
    with ZipFile(path, 'x', compression=ZIP_DEFLATED) as archive:
        for name, body in sorted(members.items()):
            archive.writestr(name, body)
        index = {name: sha256(raw).hexdigest() for name, raw in members.items()}
        archive.writestr('manifest.json', json.dumps(index, sort_keys=True, indent=2))


def read_original(path: Path) -> dict[str, bytes]:
    """Verify all original evidence bytes before reusing a saved comparison."""
    with ZipFile(path) as archive:
        names = archive.namelist()
        wanted = (
            {'input/selected.pdb', 'manifest.json'}
            | {
                f'{case}/{name}'
                for case in (*ANCHOR_QUERIES, *DIRECT_QUERIES)
                for name in ARTIFACTS
            }
            | {f'{case}/submitted.pdb' for case in ANCHOR_QUERIES}
        )
        if len(names) != len(wanted) or set(names) != wanted:
            raise ValueError('Original archive has an unexpected artifact inventory')
        members = {n: archive.read(n) for n in names if n != 'manifest.json'}
        manifest = json.loads(archive.read('manifest.json'))
    if manifest != {name: sha256(raw).hexdigest() for name, raw in members.items()}:
        raise ValueError('Original archive artifact digest changed')
    return members


def _producer(
    exe: Path, pdb: Path, folder: Path, anchors, exit_point
) -> dict[str, bytes]:
    exe = exe.resolve(strict=True)
    if (
        sha256(exe.read_bytes()).hexdigest() != EXE_HASH
        or sha256(
            (exe.parent / 'WebChemistry.Tunnels.Core.dll').read_bytes()
        ).hexdigest()
        != CORE_HASH
    ):
        raise ValueError(
            'MOLE executable and core differ from the pinned original build'
        )
    members: dict[str, bytes] = {}
    for label, (index, search, options) in ANCHOR_QUERIES.items():
        out = tpm.get_provider_output(
            str(pdb),
            method='mole',
            mole_cmd=str(exe),
            selection=CASES['2lyz'][2],
            structure_indices=0,
            origin=puw.quantity(list(map(float, anchors[index])), 'nm'),
            origin_radius=search,
            workers=1,
            timeout=30,
            memory_mb=768,
            **options,
        )
        saved = folder / f'{label}.zip'
        out.save(saved)
        back = tpm.load_provider_output(saved, molecular_system=str(pdb))
        if back.original_data['Channels'] != out.original_data['Channels']:
            raise ArithmeticError('MOLE saved readback changed a profile')
        for name, internal in (
            ('config.xml', 'input/config.xml'),
            ('data.json', 'output/json/data.json'),
            ('stdout.txt', 'output/stdout.txt'),
            ('stderr.txt', 'output/stderr.txt'),
            *[
                (name, f'output/xml/{name}')
                for name in ARTIFACTS
                if name.endswith('.xml') and name != 'config.xml'
            ],
        ):
            members[f'{label}/{name}'] = out.run.get_artifact(internal)
        body = out.run.get_artifact('input/input.pdb')
        members[f'{label}/submitted.pdb'] = body
        reference = members.setdefault('input/selected.pdb', body)
        if list(map(_atom_row, _source_rows(reference))) != list(
            map(_atom_row, _source_rows(body))
        ):
            raise ArithmeticError(
                'Original MOLE received different selected structures'
            )

    submitted = folder / 'selected.pdb'
    submitted.write_bytes(members['input/selected.pdb'])
    settings = {
        **os.environ,
        'DOTNET_PROCESSOR_COUNT': '1',
        'DOTNET_GCHeapHardLimit': hex(768 * 1024**2),
        'DOTNET_CLI_TELEMETRY_OPTOUT': '1',
    }
    targets = [*anchors, exit_point]
    for label, (end, axis, bottleneck) in DIRECT_QUERIES.items():
        root = ET.fromstring(members['a-default/config.xml'])
        output = folder / label
        entry, directory, tunnel = (
            root.find(name) for name in ('Input', 'WorkingDirectory', 'Params/Tunnel')
        )
        origins = root.find('Origins')
        if entry is None or directory is None or tunnel is None or origins is None:
            raise ValueError('The original CLI configuration is incomplete')
        entry.text = str(submitted)
        directory.text = str(output)
        tunnel.set('BottleneckRadius', str(bottleneck))
        origins.clear()
        origins.set('Auto', '0')
        requested = ET.SubElement(
            ET.SubElement(root, 'Paths'), 'Path', {'Axis': '1'} if axis else {}
        )
        for tag, pos in (('Start', anchors[0]), ('End', targets[end])):
            value = {k: str(float(10 * x)) for k, x in zip('XYZ', pos, strict=True)}
            ET.SubElement(ET.SubElement(requested, tag), 'Point', value)
        config = folder / f'{label}.xml'
        config.write_bytes(ET.tostring(root, encoding='utf-8'))
        child = subprocess.run(
            [str(exe), str(config)],
            cwd=folder,
            env=settings,
            timeout=30,
            capture_output=True,
            check=True,
        )
        for name, item in (
            ('config.xml', config.read_bytes()),
            ('data.json', (output / 'json/data.json').read_bytes()),
            ('stdout.txt', child.stdout),
            ('stderr.txt', child.stderr),
            *[
                (name, (output / 'xml' / name).read_bytes())
                for name in ARTIFACTS
                if name.endswith('.xml') and name != 'config.xml'
            ],
        ):
            members[f'{label}/{name}'] = item
    return members


def _source_rows(raw: bytes) -> list[str]:
    return [
        line
        for line in raw.decode('ascii').splitlines()
        if line.startswith(('ATOM  ', 'HETATM'))
    ]


def _atom_row(line: str) -> tuple:
    return (
        line[12:16].strip(),
        line[17:20],
        tuple(F(line[i : i + 8]) for i in (30, 38, 46)),
    )


def _measure_profile(raw: dict, requested, endpoint, topo, model) -> dict:
    values = raw['samples']
    polyline = [point([F(str(v[k])) / 10 for k in 'XYZ']) for v in values]
    sampled = [clearance(model, [p])['limit_A'] for p in polyline]
    original = {
        k: min(v[k] for v in values) for k in ('Radius', 'FreeRadius', 'BRadius')
    }
    connected = clearance(model, [requested, *polyline, endpoint])
    return dict(
        source_id=raw['source_id'],
        collection=raw['collection'],
        profile_samples=len(values),
        first_to_requested_A=list(bracket(_squared(polyline[0], requested), F(0))),
        last_to_target_A=list(bracket(_squared(polyline[-1], endpoint), F(0))),
        first=_position(topo, model, polyline[0], 'rust'),
        last=_position(topo, model, polyline[-1], 'rust'),
        original_sample_min_A=original,
        common_sample_limit_A=[min(q[0] for q in sampled), min(q[1] for q in sampled)],
        common_polyline=clearance(model, polyline),
        start_connector=clearance(model, [requested, polyline[0]]),
        end_connector=clearance(model, [polyline[-1], endpoint]),
        connected_polyline=connected,
    )


def analyze(members: dict[str, bytes], pdb: Path) -> dict:
    """Compare completed provider output to the exact common input geometry."""
    topo = _capture(pdb, CASES['2lyz'][2], 'rust')
    model = _received_model(topo.dfnd, CASES['2lyz'][1])
    digest = arrays_digest(topo.dfnd.network)
    if digest != _read_pilot('2lyz')['input_arrays_sha256']:
        raise ArithmeticError('Archived radius and coordinate model changed')
    rows = _source_rows(pdb.read_bytes())
    ref = [_atom_row(rows[a.source_id]) for a in model.atoms]
    mol = [_atom_row(line) for line in _source_rows(members['input/selected.pdb'])]
    if ref != mol:
        raise ArithmeticError(
            'MOLE selected atom labels or decimal coordinates changed'
        )
    anchors, endpoint, _ = fixed_points()
    results = {}
    for label in (*ANCHOR_QUERIES, *DIRECT_QUERIES):
        observation = original_outcome(
            members[f'{label}/data.json'], members[f'{label}/stdout.txt']
        )
        profiles = observation.pop('profiles')
        if label in ANCHOR_QUERIES:
            submission = members[f'{label}/submitted.pdb']
            if list(map(_atom_row, _source_rows(submission))) != ref:
                raise ArithmeticError(
                    'An original submission changed atom labels or coordinates'
                )
            i, search, options = ANCHOR_QUERIES[label]
            options = dict(**options, origin_radius_A=search)
            start, stop = anchors[i], endpoint
        else:
            i, axis, bottleneck = DIRECT_QUERIES[label]
            options = dict(axis=axis, bottleneck_A=bottleneck, origin_radius_A=5.0)
            start, stop = anchors[0], [*anchors, endpoint][i]
        assessed = [
            _measure_profile(item, start, stop, topo, model) for item in profiles
        ]
        for row in observation['user_origins']:
            row['displacement_A'] = list(
                bracket(
                    _squared(point([F(str(row[k])) / 10 for k in 'XYZ']), start), F(0)
                )
            )
        results[label] = dict(**observation, **options, profiles=assessed)
    return dict(
        schema=SCHEMA,
        mole_version=VERSION,
        executable_sha256=EXE_HASH,
        core_sha256=CORE_HASH,
        source_pdb_sha256=model.source_sha256,
        input_arrays_sha256=digest,
        submitted_pdb_sha256=sha256(members['input/selected.pdb']).hexdigest(),
        submitted_atom_count=len(mol),
        queries=results,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mole', type=Path)
    parser.add_argument('--original', type=Path, default=STUDY / 'mole_original_v1.zip')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.mole is not None and (args.original.exists() or args.output is None):
        parser.error('For original execution specify fresh archive and report paths')
    with TemporaryDirectory(prefix='topomt-lysozyme-mole-') as scratch:
        folder = Path(scratch)
        source = extract_pdb(folder)
        if args.mole is None:
            originals = read_original(args.original)
        else:
            a, h, _ = fixed_points()
            originals = _producer(args.mole, source, folder, a, h)
            _archive_write(args.original, originals)
        row = analyze(originals, source)
    if args.output:
        with args.output.open('x') as handle:
            json.dump(row, handle, sort_keys=True, indent=2)
            handle.write('\n')
    elif record_digest(row) != record_digest(
        json.loads((STUDY / 'mole_comparison_v1.json').read_text())
    ):
        raise ArithmeticError('The saved MOLE comparison changed')
    print(
        '2LYZ original MOLE',
        record_digest(row),
        {k: (s['found_origin'], len(s['profiles'])) for k, s in row['queries'].items()},
    )
