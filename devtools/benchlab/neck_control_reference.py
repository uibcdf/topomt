"""Independently certify the neck displacement, four exits and axial volumes."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from itertools import product
from pathlib import Path

from devtools.benchlab.chamber_lineage_evaluation import _read, _sum_bounds
from devtools.benchlab.four_window_chamber_reference import (
    REFERENCE_SHA,
    _measure,
    registration,
)
from devtools.benchlab.four_window_chamber_study import _agree
from devtools.benchlab.neck_control_predictions import (
    INPUT,
    PROTOCOL,
    STATES,
    config,
    model,
)
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest

PREDICTIONS = 'b1d2694c70b980e76af5cb114c6d2350c209c8e1b70be97388d13ac4a2f1e38f'


def sections(state: str, source: Model) -> dict:
    """Partition habitable space into the hub and fixed physical strips of each arm."""
    h = Fraction(config()['spacing_nm'])
    hull = source.domain
    assert isinstance(hull, Box)

    def box(x0, x1, y0, y1):
        return Box(
            point((h * x0, h * y0, hull.lower[2])),
            point((h * x1, h * y1, hull.upper[2])),
        )

    half = Fraction(1, 2)
    result = {'hub': (box(-half, half, -half, half), 'hub', True)}
    for arm, sign, axis, end in [
        ('west', -1, 0, 3),
        ('north', 1, 1, 2),
        ('south', -1, 1, 2),
        ('east', 1, 0, 3),
    ]:
        bins: list[tuple[str, Fraction | int, int, bool]] = [('inner', half, 1, True)]
        if arm == 'east':
            bins.extend(
                [('strip', 1, 2, state == 'moved_neck'), ('outer', 2, 3, False)]
            )
            if state == 'long_arm':
                bins.append(('extension', 3, 4, False))
        else:
            bins.append(('outer', 1, end, False))
        for name, a, b, central in bins:
            lo, hi = sorted((sign * a, sign * b))
            slab = box(lo, hi, -half, half) if axis == 0 else box(-half, half, lo, hi)
            result[arm + '_' + name] = (slab, arm, central)
    return result


def landmarks(state: str, source: Model) -> tuple[Box, dict, dict]:
    """Reveal the physical windows and exterior mouth positions for evaluation."""
    box, tips, necks = registration()
    h = Fraction(config()['spacing_nm'])
    if state == 'moved_neck':
        k = h * config()[state]['east_neck_lattice']
        necks['east'] = point((k, 0, 0))
        box = Box(box.lower, point((k, *box.upper[1:])))
    assert isinstance(source.domain, Box)
    tips['east'] = point((source.domain.upper[0], 0, 0))
    return box, tips, necks


def construction(state: str, source: Model) -> dict:
    """Check the tiled separating planes, off-axis route and dry corner voxels."""
    h = Fraction(config()['spacing_nm'])
    hull = source.domain
    assert isinstance(hull, Box)
    grid = [
        range(int(lo / h), int(hi / h) + 1) for lo, hi in zip(hull.lower, hull.upper)
    ]
    atoms = {a.center: a.radius for a in source.atoms}
    _, tips, necks = landmarks(state, source)
    intact = {}
    for name, neck in necks.items():
        if name == 'center':
            continue
        axis = next(i for i, x in enumerate(neck) if x)
        sites = product(
            *(g if j != axis else [int(neck[axis] / h)] for j, g in enumerate(grid))
        )
        positions = (point([v * h for v in site]) for site in sites)
        intact[name] = neck not in atoms and all(
            atoms.get(p) == h / 2 for p in positions if p != neck
        )
    corner_centers = [
        point([k * h for k in site]) for site in product(*grid) if site[0] and site[1]
    ]
    corner_cover = (
        all(atoms.get(p) == h / 2 for p in corner_centers)
        and (h / 2 + source.probe) ** 2 >= 3 * h * h / 4
    )
    high = point((0, 0, h / 8))
    past = point((3 * h / 2, 0, h / 8))
    return dict(
        intact_window_tiles=intact,
        strict_segment_past_old_neck=(
            segment_is_free(source, tips['center'], high)
            and segment_is_free(source, high, past)
        ),
        outside_arm_strips_covered=corner_cover,
    )


def reference(state: str) -> dict:
    """Verify each hull and central cut and integrate the open spatial reference."""
    _read('neck_predictions_v1.json.gz', PREDICTIONS)
    previous = _read('reference_v1.json', REFERENCE_SHA)['profiles']['chamber']
    budget = VolumeRequest(absolute_nm3=Fraction(config()['absolute_volume_width_nm3']))
    radii = config()['probe_radii_nm']
    cuts = []
    for i, r in enumerate(radii):
        source = model(state, r)
        box, tips, necks = landmarks(state, source)
        if state == 'baseline':
            old = next(c for c in previous if c['probe_nm'] == r)
            central = old['central']
            hull = old['hull'] if i else _measure(source, tips, budget)
        else:
            hull = _measure(source, tips, budget if i == 0 else None)
            central = _measure(replace(source, domain=box), necks, budget)
        if (
            central['model_sha256'] != replace(source, domain=box).digest
            or hull['model_sha256'] != source.digest
        ):
            raise ValueError(
                'The reference belongs to different atoms, domain or probe'
            )
        cuts.append(
            dict(
                probe_nm=r,
                hull=hull,
                central=central,
                geometry=construction(state, source),
            )
        )
    source = model(state, radii[0])
    spatial = {}
    for name, (box, arm, central_flag) in sections(state, source).items():
        section = _measure(replace(source, domain=box), {}, budget)
        spatial[name] = dict(
            arm=arm,
            central=central_flag,
            volume_nm3=section['volume_nm3'],
            model_sha256=section['model_sha256'],
            certificate_sha256=section['volume_certificate_sha256'],
        )
    for key, rows in [
        ('hull', spatial.values()),
        ('central', [v for v in spatial.values() if v['central']]),
    ]:
        if not _agree(
            _sum_bounds(v['volume_nm3'] for v in rows), cuts[0][key]['volume_nm3']
        ):
            raise ValueError(
                f'Independent arm and hub sections do not reconcile with the {key}'
            )
    return dict(cuts=cuts, sections=spatial)


def write_reference(output: Path, states: dict) -> None:
    """Store the independent certificates and their relation to the frozen predictions."""
    if set(states) != set(STATES):
        raise ValueError('All three controls are required')
    result = dict(
        schema='topomt.benchlab.neck-controls.reference/1',
        unit='nm**3',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        predictions_sha256=PREDICTIONS,
        states=states,
    )
    output.write_bytes(
        gzip.compress(
            json.dumps(result, sort_keys=True, separators=(',', ':')).encode(), mtime=0
        )
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    write_reference(args.output, {s: reference(s) for s in STATES})
