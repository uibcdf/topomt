"""Bind the packaged DFND inputs to studies and queue distinct missing profiles."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np

from devtools.benchlab.catalog_topology import _check_public, run_pdb
from devtools.benchlab.synthetic_inventory import CATALOG, ROOT, STUDIES, inventory
from devtools.dfnd import build_synthetic_catalog as builders
from devtools.reference_validator.model import (
    decode_point,
    decode_scalar,
    record_digest,
)

RECORD = ROOT / 'devguide/evidence/synthetic_source_profiles_v1.json'
WELLS = ('blind_well_d8_r6', 'blind_well_d12_r6')
CAPSULE = Path('devguide/evidence/reference_validator_larger_systems_v1')
TETRA = 'tetrahedron_void'
# Each remaining input has a scientific question even when another system
# has the same nominal shape. A dry or mixed study needs its own controls.
PENDING = {
    'wall_sampling': (
        'hollow_sphere_void',
        'hollow_sphere_pocket',
        'hollow_sphere_leaky',
        'pathological_undersampled_sphere',
        'two_openings_open',
    ),
    'local_shape': ('surface_cleft', 'surface_funnel', 'pathological_pocket_in_pocket'),
    'separation': ('onion_shells_3', 'pathological_star_void', 'two_chambers_septum'),
    'packing': (
        'swiss_cheese_sparse',
        'packed_blob_dense',
        'pathological_packed_blob_loose',
    ),
    'relief': ('tetrahedron_spike', 'tetrahedron_spike_2'),
    'interfaces': (
        'two_blocks_fused',
        'two_blocks_interface',
        'two_blocks_interface_slabs',
        'two_blocks_interface_wide_gap',
        'three_blocks_interface',
        'interface_pocket',
        'interface_pocket_open',
    ),
}


def check_alias(raw: bytes, canonical: bytes) -> None:
    """Check the one missing alternate-location column without changing either file."""
    projected = b'\n'.join(
        row[:16] + b' ' + row[16:] if row.startswith(b'HETATM') else row
        for row in raw.split(b'\n')
    )
    if projected != canonical:
        raise ValueError('Historical tube and canonical PDB differ beyond column 17')


def _source(case: str) -> Path:
    return CATALOG / f'{case}.pdb'


def _rows(case: str) -> list[str]:
    return [s for s in _source(case).read_text().splitlines() if s.startswith('HETATM')]


def _xyz(row: str) -> tuple[F, F, F]:
    return F(row[30:38]), F(row[38:46]), F(row[46:54])


def well_reference(case: str) -> dict:
    """Read the accepted independent result for the exact decimal PDB model."""
    if case not in WELLS:
        raise ValueError('Expected one of the two archived well models')
    with ZipFile(ROOT / CAPSULE / 'receiving.zip') as saved:
        model = json.loads(saved.read(f'{CAPSULE}/cases/{case}/model.json'))
        ref = json.loads(
            saved.read(
                f'{CAPSULE}/benchmark/{case}/serial/repeat_0/receiving/verification.json'
            )
        )
    if not (
        model['source_sha256'] == sha256(_source(case).read_bytes()).hexdigest()
        and model['interpretation'] == 'exact_rational_nm'
        and model['domain']['kind'] == 'center_hull'
        and decode_scalar(model['probe']) == F(7, 50)
        and ref['model_sha256'] == record_digest(model)
        and ref['verification_status'] == 'accepted'
        and ref['topology_complete']
        and ref['boundary_status'] == 'resolved'
    ):
        raise ValueError('Well source and certificate disagree')
    for i, (atom, row) in enumerate(zip(model['atoms'], _rows(case), strict=True)):
        if (
            atom['source_id'] != i
            or int(row[6:11]) != i + 1
            or decode_point(atom['center']) != tuple(v / 10 for v in _xyz(row))
            or decode_scalar(atom['radius']) != F(47, 250)
        ):
            raise ValueError('Well atom mapping changed')
    return ref


def tetrahedron_reference(probe: F) -> tuple[int, int]:
    """Count regions and openings of the four-argon input above edge closure."""
    centers = [_xyz(row) for row in _rows(TETRA)]
    a = F('2.121')
    if centers != [(a, a, a), (a, -a, -a), (-a, a, -a), (-a, -a, a)]:
        raise ValueError('Unexpected regular tetrahedron')
    expanded2 = (probe + F('1.88')) ** 2
    if expanded2 < 2 * a * a:
        raise ValueError('Open edges require a different aperture count')
    return int(expanded2 < 3 * a * a), 4 if expanded2 < 8 * a * a / 3 else 0


def receive(case: str, probe: float) -> dict:
    """Check source order, strict physical incidence and the public parent/child map."""
    if case == TETRA:
        expected = tetrahedron_reference(F(str(probe)))
    elif case in WELLS and probe == 1.4:
        reference = well_reference(case)
        expected = reference['n_components'], reference['n_boundary_patches']
    else:
        raise ValueError('No independent reference for this case and probe')
    topo = run_pdb(_source(case), probe)
    data = topo.dfnd
    net = data.network
    rows = _rows(case)
    np.testing.assert_array_equal(net.atom_indices_map, np.arange(len(rows)))
    # The validator uses exact decimal PDB positions. Keep the binary64
    # receiving check separate from that reference's certified volume.
    xyz = np.asarray([_xyz(row) for row in rows], dtype=float) / 10
    np.testing.assert_allclose(net.atom_coords, xyz, rtol=0, atol=5e-16)
    np.testing.assert_allclose(net.atom_radii, 0.188, rtol=0, atol=5e-17)
    np.testing.assert_allclose(
        data.dfn.query.probe_radius, probe / 10, rtol=0, atol=5e-17
    )
    graph = data.dfn.region_graph
    actual = len(graph['components']), len(graph['openings'])
    if actual != expected:
        raise ArithmeticError(
            f'{case} at {probe} Å: expected {expected}, received {actual}'
        )
    result = dict(
        atoms=len(rows),
        components=actual[0],
        openings=actual[1],
        public=dict(_check_public(topo, graph)),
    )
    if case in WELLS:
        (pocket,) = topo.get_features(by='type', value='pocket')
        depth = topo.get_feature_depth_profile(pocket.feature_id)
        result.update(depth=depth['max_depth_hops'], regions=len(depth['regions']))
    return result


def _evidence(case: str, study: Path, digest: str) -> Path:
    """Require bytes or an explicit source digest in the primary unit."""
    if (study / 'identity.json').is_file():
        path = study / f'artifacts/{case}_v1/input.pdb'
        if sha256(path.read_bytes()).hexdigest() == digest:
            return path
    elif (study / 'reference.py').is_file():
        path = study / 'reference.py'
        if digest in path.read_text():
            return path
    else:
        for path in sorted(study.glob('*.json*')):
            if not path.name.startswith(('reference_v1.', f'{case}_roof_depth_v1.')):
                continue
            raw = path.read_bytes()
            receipt = json.loads(gzip.decompress(raw) if path.suffix == '.gz' else raw)
            if digest in (receipt.get('pdb_sha256'), receipt.get('input_sha256')):
                return path
    raise ValueError(f'Unbound study source for {case}')


def reconcile() -> dict:
    """Classify sources by identity without inferring scientific coverage from names."""
    current = inventory()
    entries = current['catalogue_entries']
    queue = {name: question for question, names in PENDING.items() for name in names}
    if len(queue) != sum(map(len, PENDING.values())):
        raise ValueError('Repeated pending input')
    sources = {}
    with TemporaryDirectory() as scratch:
        exported = Path(scratch) / 'generated.pdb'
        for case, build, probe, _ in builders.CATALOG:
            data = build()
            data.to_pdb(exported)
            raw = _source(case).read_bytes()
            canonical = builders.PDB_ALIASES.get(case, case)
            if case != canonical:
                check_alias(raw, _source(canonical).read_bytes())
            if exported.read_bytes() != _source(canonical).read_bytes():
                raise ValueError(f'Changed export or atom order for {case}')
            # Use the rounded PDB and explicit *ordered* builder radii.
            # An alias has the same model only through its canonical source.
            digest = entries[f'{case}.pdb']['sha256']
            profile = dict(
                pdb=sha256(exported.read_bytes()).hexdigest(),
                radii_A=data.radii.tolist(),
                probe_A=probe,
            )
            row = dict(
                sha256=digest,
                atoms=data.n_atoms,
                probe_A=probe,
                profile_sha256=record_digest(profile),
            )
            sources[case] = row
            if case != canonical:
                row.update(route='alias', canonical=canonical)
                continue
            if case in queue:
                if f'{case}.pdb' not in current['unresolved_catalogue_entries']:
                    raise ValueError(f'Review the new study match for {case}')
                row.update(route='pending', question=queue[case])
                continue
            study = STUDIES / case
            if case.startswith('pocket_intruder_'):
                study = STUDIES / 'pocket_intruder'
            elif not study.is_dir():
                study = STUDIES / case.removeprefix('pathological_')
            page = (study / 'index.md').relative_to(ROOT).as_posix()
            if page not in current['navigable_study_indices']:
                raise ValueError(f'Missing indexed study for {case}')
            row['study'] = page
            if case in WELLS:
                row.update(
                    route='received_well',
                    model_sha256=well_reference(case)['model_sha256'],
                )
            elif case == TETRA:
                tetrahedron_reference(F(str(probe)))
                row.update(route='analytic')
            else:
                evidence = _evidence(case, study, digest)
                row.update(
                    route='study', evidence=evidence.relative_to(ROOT).as_posix()
                )
    if {f'{k}.pdb' for k in sources} != set(
        entries
    ) or not queue.keys() <= sources.keys():
        raise ValueError('Catalogue, generators and pending profiles differ')
    return dict(schema='topomt.benchlab.synthetic-source-profiles/1', sources=sources)


if __name__ == '__main__':
    print(json.dumps(reconcile(), sort_keys=True, indent=2))
