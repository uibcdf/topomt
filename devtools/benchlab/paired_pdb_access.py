"""Replay the deposited 3PGF anchor check from #204, one full view at a time."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from time import perf_counter

import molsysmt as msm
import numpy as np

import topomt as tpm
from topomt import pyunitwizard as puw

SOURCE = '6ceaf66481bccd5d820f14ea74146532b4f3329843df43cdf84e525b0e3ffa80'
RING = ('C1', 'C2', 'C3', 'C4', 'C5', 'O5')
# Frozen in the deposited frame by ElastNetMT, independent of DFND.
DIRECTIONS = {
    '1': (-0.5719913334756822, -0.6218480117140353, 0.534912109375),
    '2': (-0.9930471278907603, -0.027325894650904216, 0.114501953125),
}


def clear_ray(origin, direction, xyz, radii, probe) -> bool:
    """Check the entire half-line in the exact binary64 input model."""
    vector = tuple(map(F, direction))
    norm2 = sum(d * d for d in vector)
    if not norm2:
        raise ValueError('A ray needs a nonzero direction')
    point = tuple(map(F, origin))
    for center, radius in zip(xyz, radii, strict=True):
        delta = [F(x) - p for x, p in zip(center, point, strict=True)]
        along = max(0, sum(x * d for x, d in zip(delta, vector, strict=True)))
        gap = sum(x * x for x in delta) - (F(radius) + F(probe)) ** 2
        if gap * norm2 <= along**2:
            return False
    return True


def prepare(path: Path) -> tuple:
    """Preserve archive chain identities and the deposited maltose atom order."""
    if sha256(path.read_bytes()).hexdigest() != SOURCE:
        raise ValueError('Expected the frozen 3PGF mmCIF of #204')
    ms = msm.convert(str(path), to_form='molsysmt.MolSys', structure_indices=0)
    labels, authors = msm.get(ms, element='chain', chain_id=True, chain_name=True)
    copies = dict(zip(labels, authors, strict=True))
    if [copies[k] for k in 'ABCD'] != list('AHLB'):
        raise ValueError('Unexpected chain map')
    sites = msm.get(ms, element='atom', alternate_location=True)[0]
    if len(sites) != 72 or not all(
        'A' in site['location_id'] for site in sites.values()
    ):
        raise ValueError('Unexpected alternate sites')
    msm.build.solve_atoms_with_alternate_location(
        ms, selection=list(sites), location_id='A'
    )
    chains, groups, names = msm.get(
        ms, element='atom', chain_id=True, group_id=True, atom_name=True
    )
    groups_by_chain = {k: np.flatnonzero(np.asarray(chains) == k) for k in 'ABCD'}
    receptor = groups_by_chain['A']
    assembly = np.sort(np.concatenate([groups_by_chain[k] for k in 'ABC']))
    sugar = groups_by_chain['D']
    if len(receptor) != 2777 or len(sugar) != 23:
        raise ValueError('Unexpected receptor or sugar size')
    xyz = np.asarray(puw.get_value(msm.get(ms, coordinates=True)[0], to_unit='nm'))
    lookup = {(str(groups[i]), names[i]): int(i) for i in sugar}
    if len(lookup) != len(sugar):
        raise ValueError('Ambiguous sugar atom key')
    rings = {k: [lookup[k, name] for name in RING] for k in DIRECTIONS}
    # The neighborhood identifies the transfer reference only. Both
    # occupancies always include the complete receptor.
    distances = np.linalg.norm(xyz[receptor, None] - xyz[sugar], axis=2)
    wall = receptor[distances.min(axis=1) <= 0.45]
    if len(wall) != 63:
        raise ValueError('Unexpected mapping neighborhood')
    return ms, xyz, dict(R=receptor, RF=assembly), rings, wall


def wall_indices(topo, samples: list[dict]) -> dict:
    """Read a wall only after both point records are available."""
    walls = {}
    for sample in samples:
        fid = sample['feature_id']
        if fid is None:
            continue
        if fid not in walls:
            walls[fid] = topo.get_feature_atom_contacts(fid)
        if walls[fid]['component_key'] != sample['component_key']:
            raise ValueError('Wall and point have different owners')
    return {key: row['wall_atom_indices'] for key, row in walls.items()}


def _emit(stage, start, **values):
    print(
        json.dumps(
            dict(
                stage=stage,
                elapsed_s=perf_counter() - start,
                peak_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
                **values,
            )
        ),
        flush=True,
    )


def run(path: Path, view: str, probe: float, *, walls: bool, dry: str) -> None:
    """Flush completed phases so a costly wall cannot hide a point measurement."""
    start = perf_counter()
    ms, xyz, selections, rings, mapping = prepare(path)
    ids = selections[view]
    radii = msm.physchem.get_atomic_radius(
        ms, element='atom', selection=ids, definition='vdw'
    )
    radii_nm = np.asarray(puw.get_value(radii, to_unit='nm'))
    _emit(
        'prepared',
        start,
        source_sha256=SOURCE,
        view=view,
        probe_A=probe,
        dry=dry,
        atoms=len(ids),
        indices_sha256=sha256(ids.astype('<i8').tobytes()).hexdigest(),
        mapping=mapping.tolist(),
        rings=rings,
    )
    start = perf_counter()
    topo = tpm.get_topography(
        ms,
        selection=ids.tolist(),
        method='dfnd',
        structure_indices=0,
        hydrogen_policy='include',
        probe_radius=puw.quantity(probe, 'angstrom'),
        connectivity_policy='shared_faces',
        dry_adjacency=dry,
        min_size=0,
        workers=1,
        backend='rust',
    )
    atoms = topo.dfnd.mesh.atoms
    np.testing.assert_array_equal(atoms.index_map, ids)
    np.testing.assert_array_equal(atoms.coords, xyz[ids])
    np.testing.assert_array_equal(atoms.radii, radii_nm)
    _emit('capture', start, features=len(topo.features))
    samples = []
    for key, ring in rings.items():
        center = xyz[ring].mean(axis=0)
        start = perf_counter()
        profile = topo.get_probe_access_profile(
            puw.quantity(center, 'nm'), backend='rust'
        )
        (sample,) = profile['samples']
        samples.append(sample)
        elapsed = perf_counter() - start
        radius = float(puw.get_value(sample['probe_radius'], to_unit='nm'))
        free = clear_ray(center, DIRECTIONS[key], atoms.coords, atoms.radii, radius)
        openings = sample['openings']
        _emit(
            'point',
            start,
            ring=key,
            point_s=elapsed,
            center_nm=center.tolist(),
            fit_interval_nm=[
                float(puw.get_value(x, to_unit='nm'))
                for x in profile['fit_limit_interval']
            ],
            hull=profile['hull'],
            fit=sample['fit'],
            access=sample['access'],
            ray_clear=free,
            feature_id=sample['feature_id'],
            component_key=sample['component_key'],
            result_key=sample['result_key'],
            openings=openings,
        )
        if not (
            free
            and profile['hull'] == 'interior'
            and sample['fit'] == 'free'
            and sample['access'] == 'open'
            and openings
            and sample['feature_id'] is not None
        ):
            raise ArithmeticError(
                'Inspect DFND and independent ray at this mapped center'
            )
    if walls:
        start = perf_counter()
        _emit('walls', start, wall_atom_indices=wall_indices(topo, samples))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('view', choices=('R', 'RF'))
    parser.add_argument('probe', type=float, choices=(1.0, 1.4))
    parser.add_argument('--walls', action='store_true')
    parser.add_argument('--dry', choices=('face', 'positive_area'), default='face')
    args = parser.parse_args()
    run(args.source, args.view, args.probe, walls=args.walls, dry=args.dry)
