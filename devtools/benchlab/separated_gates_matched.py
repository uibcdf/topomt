"""Match original pocket supports to exact passages on the same six sites."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

import numpy as np

import topomt as tpm
from devtools.benchlab.catalog_topology import _received_model
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.geometry import segment_is_free
from docs.content.benchlab.synthetic.separated_gates import study as gates
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd.region_graph import _probe_atlas

ORIGINAL = (
    Path(gates.__file__).parent / 'artifacts/separated_gates_v1/original_runs.json'
)


def run() -> dict:
    """Preserve both method definitions and verify the finite passage separately."""
    original = json.loads(ORIGINAL.read_text())
    pdb_sha = sha256(gates.PDB.read_bytes()).hexdigest()
    if original['source_sha256'] != pdb_sha:
        raise ValueError('Original runs used a different input')
    providers = original['observations']
    alpha = providers['AlphaSpace2']['original_pockets']
    supports = {gates.CELLS[name]: name for name in ('A', 'C')}
    if {tuple(row['pdb_serials']) for row in alpha} != set(supports):
        raise ValueError('Original AlphaSpace2 carrier supports differ')
    profiles = []
    for radius in gates.PROBES:
        topo = tpm.get_topography(
            str(gates.PDB),
            method='dfnd',
            backend='python',
            workers=1,
            min_size=0,
            connectivity_policy='shared_faces',
            probe_radius=puw.quantity(radius, 'angstroms'),
        )
        data = topo.dfnd
        graph = data.dfn.region_graph
        model = _received_model(data, pdb_sha).with_center_hull()
        reference = gates.reference(radius)
        atlas = _probe_atlas(data.network, data.dfn.query.probe_radius, 'python')
        lookup = _AnchorLookup(data, graph, atlas)
        coordinates = {a.source_id + 1: a.center for a in model.atoms}
        # Identical closed-face positions to those supplied to the checker.
        anchors = gates.gate_points(
            np.asarray([coordinates[i] for i in range(1, 7)], dtype=object)
        )
        a, b = [puw.quantity(list(anchors[name]), 'nm') for name in ('AB', 'BC')]
        passage = topo.get_point_passage(a, b, backend='python')
        connected = reference['hull']['gates_connected']
        if passage['status'] != ('connected' if connected else 'separate'):
            raise ArithmeticError('DFND and the independent hull certificate differ')
        height = Fraction(39, 20) * anchors['AB'][2]
        route = (
            point(anchors['AB'].tolist()),
            point((anchors['AB'][0] / 2, 0, height)),
            point((anchors['BC'][0] / 2, 0, height)),
            point(anchors['BC'].tolist()),
        )
        detour = all(segment_is_free(model, x, y) for x, y in pairwise(route))
        if detour != connected or reference['B']['gates_connected'] != connected:
            raise ArithmeticError('The proposed whole-hull detour changed')
        matched = {}
        for cell in graph['cells']:
            serials = tuple(sorted(int(i) + 1 for i in cell['atom_indices']))
            if serials not in supports:
                continue
            nodes = [graph['nodes'][i] for i in cell['region_ids']]
            (witness,) = [tuple(map(Fraction, row['witness_nm'])) for row in nodes]
            location = lookup.locate(witness)
            if location['component_id'] is None:
                raise ArithmeticError('Carrier witness lacks a DFND component')
            matched[supports[serials]] = dict(pdb_serials=serials, location=location)
        original_profiles = [
            row
            for row in providers['OpenCASTp']['profiles']
            if row['probe_A'] == radius
        ]
        if (
            set(matched) != {'A', 'C'}
            or not original_profiles
            or any(
                {tuple(row['pdb_serials']) for row in p['features']} != set(supports)
                for p in original_profiles
            )
        ):
            raise ArithmeticError('Some original pocket supports lack a match')
        owners = {row['location']['component_id'] for row in matched.values()}
        if (len(owners) == 1) != connected:
            raise ArithmeticError('Carrier matches disagree with the checked passage')
        profiles.append(
            dict(
                probe_A=radius,
                reference=reference,
                matched=matched,
                passage=passage['status'],
                detour_certified=detour,
                detour_nm=[list(map(str, p)) for p in route],
                opencastp_original=original_profiles,
            )
        )
    return dict(
        schema='topomt.benchlab.separated-gates-matched/1',
        pdb_sha256=pdb_sha,
        original_runs_sha256=sha256(ORIGINAL.read_bytes()).hexdigest(),
        alphaspace2_original=alpha,
        profiles=profiles,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    report = run()
    with args.output.open('x') as output:
        json.dump(report, output, indent=2, sort_keys=True)
        output.write('\n')
