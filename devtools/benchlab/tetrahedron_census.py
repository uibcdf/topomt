"""Replay the narrow tube's local connectivity on the actual DFND tetrahedra."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from itertools import cycle, islice
from pathlib import Path

import molsysmt as msm
import numpy as np
import pyunitwizard as puw

from devtools.benchlab.ball_study import receive
from devtools.benchlab.tetrahedron_connectivity import count_regions
from devtools.reference_validator.model import Atom, Model, Tetrahedron, point, scalar


def tube_census(probe_angstroms: float, mixed: bool = False) -> dict:
    """Count components on the original mesh, optionally cycling C/N/O/S radii."""
    source = (
        Path(__file__).resolve().parents[2]
        / 'docs/content/benchlab/synthetic'
        / 'straight_tube_narrow_dense'
    )
    topo = receive(source, probe_angstroms)
    xyz = puw.get_value(topo.input_context.coordinates, to_unit='nm')
    radii = topo.input_context.radii
    if mixed:
        system = topo.input_context.recover_molecular_system()
        elements = list(islice(cycle(('C', 'N', 'O', 'S')), len(xyz)))
        msm.set(system, element='atom', atom_type=elements)
        radii = msm.physchem.get_atomic_radius(system, element='atom', definition='vdw')
    rs = puw.get_value(radii, to_unit='nm')
    atoms = tuple(
        Atom(i, point(row.tolist()), scalar(float(r)))
        for i, (row, r) in enumerate(zip(xyz, rs, strict=True))
    )
    digest = sha256(
        np.asarray(xyz, dtype='<f8').tobytes() + np.asarray(rs, dtype='<f8').tobytes()
    ).hexdigest()
    probe = scalar(float(topo.dfnd.raw['parameters']['query']['probe_radius']))
    histogram: Counter[int] = Counter()
    rules: Counter[str] = Counter()
    flat = 0
    for row in topo.dfnd.raw['tetrahedra']:
        try:
            domain = Tetrahedron(
                tuple(atoms[i].center for i in row['local_atom_indices'])
            )
        except ValueError as exc:
            if str(exc) != 'Degenerate tetrahedral domain':
                raise
            flat += 1
            continue
        model = Model(
            atoms, probe, domain, digest, interpretation='received_binary64_nm'
        )
        count, rule = count_regions(model)
        histogram[count] += 1
        rules[rule] += 1
    return dict(
        probe_angstroms=probe_angstroms,
        radii='cyclic C/N/O/S' if mixed else 'original Ar',
        coordinates_radii_nm_sha256=digest,
        flat=flat,
        components_per_tetrahedron=dict(sorted(histogram.items())),
        rules=dict(rules),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--probe', type=float, default=1.4, help='probe radius in angstroms'
    )
    parser.add_argument(
        '--mixed', action='store_true', help='apply the controlled C/N/O/S radius cycle'
    )
    args = parser.parse_args()
    print(json.dumps(tube_census(args.probe, args.mixed), indent=2))
