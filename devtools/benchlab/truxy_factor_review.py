"""Cross-check fixed-mesh T-Ruxy alternatives against TopoMT's SciPy receipts."""

import argparse
import json
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

from devtools.reference_validator.model import record_digest

EVIDENCE = Path(__file__).resolve().parents[2] / 'devguide/evidence'
RECORD = EVIDENCE / 'truxy_factor_review_2026_12_31.json'
MANIFEST = '913b62eef49ee657a3dd131466323edfc695b28cdf8608552fccb0031a8bd1fb'
CLIPPERS = {
    '26806f30dd45bfe79dc81fc1f775f7597906a791f35720fbc411b044ab6fa61e': '13',
    '38dcaddcce45dbdea3792b74abb17e4078cf145319e940535c4c5e8ef53ca5de': '13+16',
}
BRIDGE = '1071a37cc80423967ee03e9efc8428eeb0deb8052f8c918031b3f98306a8956b'
RADII = {
    'separated_gates': (0.14, 0.141, 0.142),
    '2pk4': (0.14, 0.15, 0.16),
    '5cna': (0.14,),
}


def _controls():
    source = EVIDENCE / 'truxy_cpu_public_readback_2026_12_30.json'
    return {c: d['scipy'] for c, d in json.loads(source.read_text())['cases'].items()}


def _contexts(case, control):
    # Recompute both input configurations from the same prepared atoms.
    # Neither triangulation nor native libraries are needed for this check.
    from devtools.benchlab.trux_provider import PDB_SHA, SOURCE
    from devtools.benchlab.trux_receiving import CASES, prepare
    from topomt.dfnd import DFNDMeshConfig
    from topomt.dfnd.identity import substrate_key

    if case == '2pk4':
        with TemporaryDirectory() as tmp, ZipFile(SOURCE) as archive:
            path = Path(tmp) / '2pk4.pdb'
            path.write_bytes(archive.read('2pk4.pdb'))
            with patch.dict(CASES, {case: (str(path), PDB_SHA)}):
                xyz, radii, ids, source = prepare(case, path)
    else:
        xyz, radii, ids, source = prepare(case, None)

    def key(config):
        return substrate_key(
            dict(
                atom_indices=ids,
                atom_coordinates=xyz,
                atom_radii=radii,
                mesh_config=config.to_dict(),
            )
        )

    if (
        source != control['source_sha256']
        or key(DFNDMeshConfig()) != control['signature']['exact']['substrate_key']
    ):
        raise ValueError('Molecular input changed')
    return key(
        DFNDMeshConfig(
            selection='array',
            structure_indices=0,
            epsilon=1e-6 * 0.1,
            hydrogen_policy='provided_atoms',
            radii_model='provided',
        )
    )


def _public(row):
    return record_digest(
        {k: v for k, v in row.items() if k not in ('context_sha256', 'result_key')}
    )


def _profile(row):
    results = row['results']
    return dict(
        source=row['input'],
        mesh=row['mesh'],
        dry=results['dry'],
        normalized=results['normalized'],
        array_key=results['public']['result_key'],
        registry=_public(results['public']),
        full=record_digest(results),
    )


def receive(directory: Path) -> dict:
    """Authenticate the archive and bind each measured arm to one reference."""
    manifest = (directory / 'SHA256SUMS').read_bytes()
    if sha256(manifest).hexdigest() != MANIFEST:
        raise ValueError('Unreviewed source manifest')
    paths = []
    for line in manifest.decode().splitlines():
        key, relative = line.split(maxsplit=1)
        path = directory / relative
        if sha256(path.read_bytes()).hexdigest() != key:
            raise ValueError(f'Changed supplier file {relative}')
        if path.parent == directory / 'science':
            paths.append(path)
    profiles: dict[str, dict] = {}
    for line in (directory / 'combo/results.jsonl').read_text().splitlines():
        row = json.loads(line)
        if 'case' in row:
            name = f'{row["case"]}/{row["nm"]}'
            profile = _profile(row)
            if profiles.setdefault(name, profile) != profile:
                raise ValueError('Reference branches disagree')
    runs = []
    for path in sorted(paths):
        header, *rows = map(json.loads, path.read_text().splitlines())
        if header['binary'] != BRIDGE:
            raise ValueError('Unexpected bridge')
        for row in rows:
            name = f'{row["case"]}/{row["nm"]}'
            if profiles[name] != _profile(row):
                raise ValueError('Full reference mismatch')
            arm = CLIPPERS[row['source_binary']]
            metrics = row['metrics']
            if row['mode'] != ('joint' if metrics else 'wide'):
                raise ValueError('Wrong center route')
            if metrics:
                arm += '+19'
            if row['case'] == '5cna':
                if [row['route'][k]['fixed_supports'] for k in ('2', '3', '4')] != [
                    289,
                    561,
                    8,
                ]:
                    raise ValueError('Wide sites changed')
                if metrics and (metrics['rows'], metrics['returned']) != (51985, 6956):
                    raise ValueError('Unexpected center counts')
            runs.append(
                dict(
                    profile=name,
                    arm=arm,
                    full=profiles[name]['full'],
                    **{k: row[k] for k in ('wall', 'strict', 'peak_kib')},
                )
            )
    arrays = {c: _contexts(c, control) for c, control in _controls().items()}
    receipt = dict(
        manifest=MANIFEST, profiles=profiles, runs=runs, array_substrates=arrays
    )
    check(receipt)
    return receipt


def check(receipt: dict) -> None:
    """Check complete arm coverage and distinguish molecular and array IDs."""
    from topomt.dfnd.identity import result_key

    expected: Counter[tuple[str, str]] = Counter()
    for case, control in _controls().items():
        signature = control['signature']
        for radius in RADII[case]:
            name = f'{case}/{radius}'
            row = receipt['profiles'][name]
            for arm in ('13', '13+16', '13+19', '13+16+19'):
                expected[name, arm] = 2 if case == '5cna' else 1
            query = dict(control['query'], probe_radius=radius)
            key = result_key(
                {'substrate_key': receipt['array_substrates'][case]}, query
            )
            if key != row['array_key'] or row['source'] != control['source_sha256']:
                raise ValueError('Wrong array identity or input')
            if radius == 0.14 and (
                row['normalized'] != signature['normalized']
                or row['dry']
                != [control['ordered_dry_edges'], control['ordered_dry_sha256']]
                or row['registry'] != _public(signature['public_readback'])
                or result_key(
                    {'substrate_key': signature['exact']['substrate_key']}, query
                )
                != signature['public_readback']['result_key']
            ):
                raise ValueError('Molecular reference mismatch')
    if receipt['manifest'] != MANIFEST or len(receipt['profiles']) != 7:
        raise ValueError('Unexpected study')
    if any(
        r['full'] != receipt['profiles'][r['profile']]['full'] for r in receipt['runs']
    ):
        raise ValueError('Run lost its reference')
    if Counter((r['profile'], r['arm']) for r in receipt['runs']) != expected:
        raise ValueError('Incomplete factorial coverage')


def summarize(receipt: dict) -> dict:
    """Return medians on the supplier's two measured 5CNA cuts per arm."""
    groups = defaultdict(list)
    for row in receipt['runs']:
        if row['profile'] == '5cna/0.14':
            groups[row['arm']].append(row)
    return {
        arm: {k: median(r[k] for r in rows) for k in ('wall', 'strict', 'peak_kib')}
        for arm, rows in groups.items()
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    args = parser.parse_args()
    print(json.dumps(receive(args.directory), sort_keys=True, indent=2))
