"""Replay strict DFND on the six exact atomic models of the BenchLab tubes."""

import argparse
import json
from collections import Counter
from contextlib import nullcontext
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile

import molsysmt as msm
import pyunitwizard as puw

import topomt as tpm
from devtools.benchlab.ball_study import quantity, read
from devtools.benchlab.check_shared_faces import check_witness_partitions
from devtools.benchlab.dry_prefilter import geometry_record
from devtools.benchlab.rust_clipping import native_clipping
from devtools.reference_validator.model import Atom, Model, point, record_digest
from devtools.reference_validator.verify.context import CheckedTopology

ROOT = Path(__file__).resolve().parents[2]
LAB = ROOT / 'docs/content/benchlab/synthetic'
CAPSULE = LAB / 'artifacts/tube_reference_comparison_v1'


def _fixture(profile):
    directory = LAB / profile['tube']
    identity = read(directory / 'identity.json')
    path = directory / identity['input']
    raw = path.read_bytes()
    digest = sha256(raw).hexdigest()
    if digest != identity['input_sha256']:
        raise ValueError('Frozen tube geometry differs from its case identity')
    fixture = json.loads(raw)
    pdb = path.with_name('input.pdb')
    if sha256(pdb.read_bytes()).hexdigest() != fixture['catalog_history']['pdb_sha256']:
        raise ValueError('Frozen tube PDB changed')
    system = msm.convert(str(pdb), to_form='molsysmt.MolSys')
    # The archived comparison received full-precision nm directly from the
    # quantity record. The PDB supplies atom identities, not coordinates.
    coords = quantity(fixture['coordinates'], 'coordinates', 'nm')
    msm.set(system, coordinates=coords[None])
    return system, fixture, digest


def _check_record(name, result):
    wet = read(LAB / 'artifacts/tube_shared_faces_v1.json')['profiles'][name]
    dry_record = (
        ROOT / 'devguide/DFND/corrections/protein_dry_prefilter_2026_12_02.json'
    )
    dry = read(dry_record)['synthetic_checks']['tube_profiles'][name]
    for expected, fields in (
        (
            wet,
            (
                'model_sha256',
                'graph_sha256',
                'public_ids_sha256',
                'features',
                'regions',
                'openings',
                'cells',
                'atoms',
            ),
        ),
        (dry, ('scientific_graph_sha256', 'dry_sha256', 'dry_counts')),
    ):
        for field in fields:
            if result[field] != expected[field]:
                raise ValueError(f'{name} differs from the recorded {field}')


def _run(
    profile, archive, members, rust_library, check_reference, *, check_record=False
):
    name = profile['id']

    def member(relative):
        key = f'outputs/{name}/{relative}'
        data = archive.read(key)
        if sha256(data).hexdigest() != members[key]:
            raise ValueError(f'Archived tube reference changed at {key}')
        return json.loads(data)

    model = Model.from_record(member('native/model.json'))
    system, fixture, digest = _fixture(profile)
    if model.source_sha256 != digest:
        raise ValueError('Reference belongs to another tube input')
    probe = puw.quantity(profile['probe_angstroms'], 'angstroms')
    with native_clipping(rust_library) if rust_library else nullcontext():
        start = perf_counter()
        topo = tpm.get_topography(
            system,
            method='dfnd',
            backend='python',
            selection=fixture['source_atom_indices'],
            probe_radius=probe,
            epsilon=quantity(fixture['epsilon'], 'epsilon', 'nm'),
            connectivity_policy='shared_faces',
            min_size=0,
        )
        elapsed = perf_counter() - start
    network, dfn = topo.dfnd.network, topo.dfnd.dfn
    atoms = tuple(
        Atom(int(i), point(row.tolist()), Fraction(float(r)))
        for i, row, r in zip(
            network.atom_indices_map,
            network.atom_coords,
            network.atom_radii,
            strict=True,
        )
    )
    if atoms != model.atoms or Fraction(dfn.query.probe_radius) != model.probe:
        raise ValueError(
            'DFND and reference need identical atom indices, centers, radii and probe'
        )
    graph = dfn.region_graph
    parents = {
        f.component_key: f.region_ids for f in topo.values() if hasattr(f, 'region_ids')
    }
    if parents != {c['component_key']: c['region_ids'] for c in graph['components']}:
        raise ValueError('Public parents differ from the strict components')
    parent_keys = {c['id']: c['component_key'] for c in graph['components']}
    mouths = {}
    for feature_id, feature in topo.items():
        if feature.feature_type == 'mouth':
            owners = {p.source_id for p in topo.parents_of(feature_id)}
            if owners != {feature.parent_component_key}:
                raise ValueError('A public Mouth lost its parent relation')
            mouths[feature.external_link_key] = (
                feature.parent_component_key,
                feature.patch_ids,
            )
    if mouths != {
        o['external_link_key']: (parent_keys[o['component_id']], o['patch_ids'])
        for o in graph['openings']
    }:
        raise ValueError('Public mouths differ from the owned hull patches')
    result = dict(
        profile=name,
        model_sha256=model.digest,
        atoms=len(atoms),
        cells=len(graph['cells']),
        regions=len(graph['components']),
        openings=len(graph['openings']),
        features=dict(Counter(f.feature_type for f in topo.values())),
        graph_sha256=record_digest(graph),
        public_ids_sha256=record_digest(
            {
                'features': sorted(
                    (f.source_id, getattr(f, 'support_key', None))
                    for f in topo.values()
                )
            }
        ),
        seconds=elapsed,
    )
    if check_reference:
        proof = member('reference/certificate.json')['topology_certificate']
        result['reference'] = check_witness_partitions(
            graph, CheckedTopology(model, proof)
        )
    if check_record:
        result.update(geometry_record(topo))
        _check_record(name, result)
    return result


if __name__ == '__main__':
    summary = read(CAPSULE / 'summary.json')
    profiles = {p['id']: p for p in summary['profiles']}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', choices=profiles, action='append')
    parser.add_argument('--rust-library', type=Path)
    parser.add_argument('--check-reference', action='store_true')
    parser.add_argument(
        '--check-record',
        action='store_true',
        help='verify the complete archived wet and dry graphs and public features',
    )
    args = parser.parse_args()
    path = CAPSULE / 'receiving.zip'
    if sha256(path.read_bytes()).hexdigest() != summary['archive_sha256']:
        raise ValueError('Archived tube comparison digest differs')
    with ZipFile(path) as archive:
        for name in args.profile or profiles:
            row = _run(
                profiles[name],
                archive,
                summary['members'],
                args.rust_library,
                args.check_reference,
                check_record=args.check_record,
            )
            print(json.dumps(row, sort_keys=True), flush=True)
