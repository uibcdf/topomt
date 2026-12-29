"""Verify the original strip captures independently after removing covered slabs."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab import strip_coverage_reference as ref
from devtools.benchlab import strip_coverage_replay as replay
from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.shape_escape_topology import _assign
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology


def reduce_model(case: str, model: Model) -> Model:
    """Retain the five nearest sheets, with the original source atom IDs."""
    if case not in ref.CASES:
        raise ValueError('Expected a uniform cut')
    end = 2 if case == 'compact' else 6
    bank = 3 if case == 'wide' else 2
    ref.check_geometry(model, end, bank)
    # Even in a gap between four sites, the discarded layers are
    # strictly covered (maximum squared distance 17/16 pitches squared).
    x, y = (n - F(3, 4) for n in (end, bank))
    domain = Box(
        point((-x * ref.P, -y * ref.P, 7 * ref.P / 4)),
        point((x * ref.P, y * ref.P, 5 * ref.P)),
    )

    # For the nearest atom on a sheet, both transverse indices round
    # strictly inside the other walls. No edge or corner sites are needed.
    def nearest_sheet(center):
        i, j, k = (v / ref.P for v in center)
        return (
            (abs(i) == end and abs(j) < bank and k > 1)
            or (abs(j) == bank and abs(i) < end and k > 1)
            or (k == 1 and abs(i) < end and abs(j) < bank)
        )

    return replace(
        model,
        domain=domain,
        atoms=tuple(a for a in model.atoms if nearest_sheet(a.center)),
    )


def verify(case: str) -> dict:
    """Map each original end and its roof projection to a checked region and patch."""
    original = controls.fixture(case)[0]
    reference = _read(
        ref.ROOT / 'strip_coverage_reference_v1.json.gz', replay.REFERENCE
    )
    saved = _read(ref.ROOT / f'strip_coverage_{case}_v1.json.gz', replay.REPLAYS[case])
    if saved['reference_sha256'] != replay.REFERENCE or saved['case'] != case:
        raise ValueError('Changed study binding')
    checks = []
    for probe, source, observed in zip(
        controls.PROBES, reference['cases'][case], saved['cuts'], strict=True
    ):
        model = replace(original, probe=probe)
        if (
            model.digest != source['model_sha256']
            or model.digest != observed['model_sha256']
        ):
            raise ValueError('A witness or owner belongs to a different cut')
        reduced = reduce_model(case, model)
        verified = CheckedTopology(reduced, topology_certificate(reduced))
        receipt = verified.result
        if not receipt['topology_complete'] or (
            receipt['n_components'],
            receipt['n_boundary_patches'],
        ) != (1, 1):
            raise ArithmeticError(
                'The finite inventory differs from one opening on one region'
            )
        anchors = [
            (
                f'end-{side}-{level}',
                point(list(map(F, p))),
                observed['parent'],
                observed['mouth'] if level else None,
            )
            for side, pair in enumerate(source['end_witnesses_nm'])
            for level, p in enumerate(pair)
        ]
        assigned = _assign(verified, anchors)
        (region,) = receipt['regions']
        (patch,) = region['boundary_patch_ids']
        if len(anchors) != 4 or assigned != {
            region['region_id']: dict(
                feature_id=observed['parent'], mouths={patch: observed['mouth']}
            )
        }:
            raise ArithmeticError(
                'The end positions disagree with their parent or its mouth'
            )
        checks.append(
            dict(
                probe_nm=str(probe),
                model_sha256=model.digest,
                validator_atoms=len(reduced.atoms),
                reduced_sha256=reduced.digest,
                certificate_sha256=receipt['certificate_sha256'],
                assignment=assigned,
            )
        )
        print(case, float(probe), len(reduced.atoms), 'verified', flush=True)
    return dict(
        schema='topomt.benchlab.strip-topology/1',
        case=case,
        replay_sha256=replay.REPLAYS[case],
        cuts=checks,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--case', choices=ref.CASES, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, verify(args.case))
