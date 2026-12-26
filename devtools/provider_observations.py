"""Inspect the public evidence in one saved example per provider family.

Run from a source checkout with `python -m devtools.provider_observations`.
The examples use different sources. Counts describe the selected artifacts.
"""

import json
from collections.abc import Iterator
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TypedDict
from zipfile import ZipFile

import molsysmt as msm

import topomt as tpm
from topomt.third_party.output import ProviderOutput

_ROOT = Path(__file__).resolve().parents[1]
_DATA = _ROOT / 'tests/data/original_local'
_HANDOFF = 'task/installed-flow-1/flow-output/nm_ps/handoff'
_ARCHIVES = (
    (
        'pocketeer/evidence/pocketeer_saved_output_public_receptor_20261106.zip',
        'structural-control',
    ),
    ('alphaspace2/evidence/alphaspace2_installed_handoff_20261106.zip', _HANDOFF),
    ('pycasta/evidence/pycasta_installed_handoff_20261106.zip', _HANDOFF),
    ('castp/evidence/castpfold_prepared_source_20261107.zip', 'qualified'),
)
_LOCAL = (
    ('pykvfinder.zip', 'source.pdb'),
    ('ghecom.zip', 'source.pdb'),
    ('p2rank.zip', 'source.pdb'),
    ('caver.zip', 'source.pdb'),
    ('mole.zip', 'source.pdb'),
    ('molovol/two_probe.zip', 'molovol/input.pdb'),
    ('hole/hole.zip', 'hole/input.pdb'),
    ('povme/povme-positive.zip', 'pisa/input.pdb'),
    ('pisa/pisa.zip', 'pisa/input.pdb'),
)


class _ObservedFields(TypedDict):
    count: int
    with_source_indices: int
    atom_roles: list[str]
    geometries: list[str]
    measurements: list[str]


def _fpocket() -> ProviderOutput:
    """Bind the preserved 1TCD files to their own PDB and test saved recovery."""
    root = _ROOT / 'topomt/third_party/fpocket/testdata'
    pdb = root / '1tcd.pdb'
    source = msm.convert(pdb, to_form='molsysmt.MolSys', get_missing_bonds=False)
    serials = [
        int(row[6:11])
        for row in pdb.read_text().splitlines()
        if row.startswith(('ATOM  ', 'HETATM'))
    ]
    ids = msm.get(source, element='atom', atom_id=True, get_missing_bonds=False)
    if len(set(serials)) != len(serials) or serials != list(map(int, ids)):
        raise ValueError('The 1TCD source must preserve every unique submitted serial')
    original = tpm.get_provider_output(
        source,
        method='fpocket',
        backend='files',
        pdb_file=pdb,
        output_dir=root / '1tcd_out',
        submitted_atom_indices=list(range(len(serials))),
        chemical_state='reference',
    )
    with TemporaryDirectory() as folder:
        bundle = Path(folder) / 'original.zip'
        original.save(bundle)
        return tpm.load_provider_output(bundle, molecular_system=source)


def _examples() -> Iterator[ProviderOutput]:
    """Read each original result through the public API with its own source."""
    yield _fpocket()
    for filename, prefix in _ARCHIVES:
        with TemporaryDirectory() as folder:
            bundle = Path(folder) / 'original.zip'
            source = Path(folder) / 'source.h5msm'
            with ZipFile(_ROOT / 'devguide' / filename) as archive:
                bundle.write_bytes(archive.read(f'{prefix}/original.zip'))
                source.write_bytes(archive.read(f'{prefix}/source.h5msm'))
            molecular_system = msm.convert(source, to_form='molsysmt.MolSys')
            result = tpm.load_provider_output(bundle, molecular_system=molecular_system)
        yield result
    for bundle_name, pdb_name in _LOCAL:
        yield tpm.load_provider_output(
            _DATA / bundle_name, molecular_system=str(_DATA / pdb_name)
        )


def _identity(output: ProviderOutput) -> dict[str, str]:
    """Keep version identifiers as recorded, independent of local installs."""
    run = output.run
    identity = {'backend': run.backend, 'run_id': run.run_id}
    metadata = run.metadata
    for field in ('version', 'distribution_version', 'api_sha256'):
        if field in metadata:
            identity[field] = metadata[field]
    return identity


def _describe(output: ProviderOutput) -> dict[str, _ObservedFields]:
    """List names observed per record kind, keeping the atom role explicit."""
    kinds = sorted({record.record_kind for record in output.records})
    result: dict[str, _ObservedFields] = {}
    for kind in kinds:
        records = [record for record in output.records if record.record_kind == kind]
        result[kind] = {
            'count': len(records),
            'with_source_indices': sum(bool(record.atom_indices) for record in records),
            'atom_roles': sorted({record.atom_role for record in records}),
            'geometries': sorted({key for r in records for key in r.geometries}),
            'measurements': sorted({key for r in records for key in r.measurements}),
        }
    return result


if __name__ == '__main__':
    panel = {
        o.run.provider: {'run': _identity(o), 'records': _describe(o)}
        for o in _examples()
    }
    print(json.dumps(panel, indent=2))
