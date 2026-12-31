"""Generate independent hull closure, occupancy and opening references."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab.depression_sections import models
from devtools.benchlab.shell_reference import Shell, bracket, probe_nm, sections
from devtools.benchlab.synthetic_inventory import CATALOG
from devtools.benchlab.synthetic_profiles import RECORD
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Model, record_digest

PROBES = {
    # Bracket the last split found by the independent count sweep.
    'hollow_sphere_void': (0.729026, 0.729027, 1.4),
    'hollow_sphere_pocket': (1.4,),
    'hollow_sphere_leaky': (1.0, 1.4, 1.8),
    'pathological_undersampled_sphere': (1.4,),
    'two_openings_open': (1.4,),
}
SCHEMA = 'topomt.benchlab.shell-topology/1'


def source(case: str, catalog: Path = CATALOG) -> Model:
    """Freeze the exact binary64 coordinates and radii, before varying the probe."""
    if case not in PROBES:
        raise ValueError('Unknown shell case')
    row = json.loads(RECORD.read_text())['sources'][case]
    if row['probe_A'] != PROBES[case][-1]:
        raise ValueError('Changed catalogue probe')
    _, numeric = models(catalog / f'{case}.pdb', row['sha256'])
    return replace(numeric, probe=F(0))


def hull(model: Model) -> Model:
    """Use the validator's verified triangular source allowance."""
    return model.with_center_hull(hull_limits=HullLimits(max_triangular_facets=244))


def reference(case: str) -> dict:
    """Certify opening history and the final two clearance thresholds."""
    model = source(case)
    shell = Shell(hull(model))

    def limits(q):
        lo, hi = bracket(q, shell.radius)
        lower = (shell.radius + probe_nm(model, lo)) ** 2
        upper = (shell.radius + probe_nm(model, hi)) ** 2
        if not lower < q < upper:
            raise ArithmeticError('Unit conversion no longer straddles the event')
        return [lo, hi]

    seal = limits(shell.seal2)
    loss = limits(shell.loss2)
    if seal[1] >= loss[0]:
        raise ValueError('This case needs a joint boundary and occupancy analysis')
    events = shell.transitions()
    probes = {*PROBES[case], *seal, loss[1]}
    if case == 'two_openings_open':
        level, before, after = events[-2]
        if (before, after) != (2, 1):
            raise ArithmeticError('The first polar closure needs separate review')
        probes.update(limits(level))
    cuts = sections(shell, shell.model, sorted(probes))
    for cut in cuts:
        q = (shell.radius + F(cut['probe_nm'])) ** 2
        expected = next((before for level, before, _ in events if level > q), 0)
        if (
            len(cut['openings']) != expected
            or bool(cut['regions']) != (q < shell.loss2)
            or bool(expected) != (q < shell.seal2)
        ):
            raise ArithmeticError('Independent slices disagree with the event sweep')
    return dict(
        schema=SCHEMA,
        case=case,
        pdb_sha256=model.source_sha256,
        atom_count=len(model.atoms),
        atom_radius_nm=str(shell.radius),
        zero_probe_box_sha256=model.digest,
        zero_probe_hull_sha256=shell.model.digest,
        power_proof_sha256=shell.proof_sha256,
        hull_plane_count=len(shell.planes),
        seal_distance_squared_nm2=str(shell.seal2),
        loss_distance_squared_nm2=str(shell.loss2),
        seal_A=seal,
        loss_A=loss,
        opening_count_changes=len(events),
        changes_sha256=record_digest([[str(q), a, b] for q, a, b in events]),
        last_changes=[[limits(q), a, b] for q, a, b in events[-5:]],
        cuts=cuts,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=PROBES)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    ref = reference(args.case)
    args.output.write_text(json.dumps(ref, sort_keys=True, indent=2) + '\n')
    print(ref['case'], record_digest(ref), ref['seal_A'], ref['loss_A'])
    for row in ref['cuts']:
        print(
            row['probe_A'],
            row['regions'],
            len(row['openings']),
            row['origin_free'],
            len(row['wall_sites']),
        )
