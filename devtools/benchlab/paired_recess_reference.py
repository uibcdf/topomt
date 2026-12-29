"""Certify two terminal recesses and their shared exterior on one exact model."""

import argparse
import gzip
import json
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab import terminal_reference as end
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.trench_recess import PITCH as H
from devtools.benchlab.trench_recess import PROBES, PROTOCOL, fixture
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import (
    reprobe_certificate,
    topology_certificate,
)

CASE = end.CASE
SIDES = ('left', 'right')
DIGESTS = {
    F(12, 128): 'cc11007d12425f4d6c13b3226f68b7686ecb542d31ced55af6c34810f067991f',
    F(14, 128): '66ca1e64b098890587d261e82ffef03c15cb55dafbaf54163cac80a7d6afd8f2',
    F(16, 128): 'c1360d4d6a4faaed72c534074b2e05782e126eb17cc31b87cb478406021604cd',
    F(17, 128): 'a066869c98ceb968a57768e485f461f8f85611d7d2d27f7a0a9713ced5e548bc',
}


def flip(p: tuple) -> tuple:
    """Reflect a physical position across the center of the course."""
    return -p[0], p[1], p[2]


def reflection(model: Model) -> dict[int, int]:
    """Require both registered half lattices, including the end caps and top."""
    terminal = fixture('terminal', model.probe)
    right = {a.center for a in terminal.atoms if a.center[0] >= 0}
    sites = {a.center: a.source_id for a in model.atoms}
    if (
        model.domain != Box(point((-7 * H, -2 * H, -3 * H)), point((7 * H, 2 * H, 0)))
        or len(sites) != len(model.atoms)
        or set(sites) != right | {flip(p) for p in right}
        or any(a.radius != H / 2 for a in model.atoms)
        or len(set(sites.values())) != len(sites)
    ):
        raise ValueError('The two halves must match the terminal control')
    return {i: sites[flip(p)] for p, i in sites.items()}


def positions() -> dict:
    """Retain the three stations and locate both interiors and both necks."""
    points = end.positions()
    for k in (*end.PLANES, 'recess'):
        p = points.pop(k)
        points['left_' + k] = flip(p)
        points['right_' + k] = p
    return points


def distal(model: Model, name: str, source: dict) -> dict:
    """Transfer a checked cap only under an exact sphere and box isometry."""
    reflection(model)
    x = end.positions()[name][0]
    original = end.distal_box(fixture('terminal', model.probe), x)
    current = end.distal_box(model, x)
    if (
        source['model_sha256'] != original.digest
        or original.domain != current.domain
        or {(a.center, a.radius) for a in current.atoms}
        != {(a.center, a.radius) for a in original.atoms}
        or source['regions'] != 1
        or source['openings'] != 1
        or source['locations']['gate']['opening'] is None
        or not source['locations']['recess']['free']
    ):
        raise ValueError('The original clipped box does not certify this recess')
    return dict(volume_nm3=source['volume_nm3'], source_model=original.digest)


def _slice(model, proof, name, mirror, original):
    x = end.positions()[name][0]
    right = end.walls(model, proof, x)
    opposite = end.walls(model, proof, -x)
    left = dict(course=opposite['recess'], recess=opposite['course'])
    for k in ('course', 'recess'):
        if sorted(mirror[i] for i in right[k]) != left[k]:
            raise ArithmeticError('Wall support breaks physical reflection')
    # The two facing half-spaces overlap in the middle. Each atom
    # sphere is too short to span both cuts, so intersecting their
    # wall supports cannot give a spurious shared site here.
    if x <= H / 2 + model.probe or set(left['recess']) & set(right['recess']):
        raise ArithmeticError('The two outer walls must have disjoint supports')
    common = sorted(set(left['course']) & set(right['course']))
    row = dict(x_nm=str(x), wall_atoms=dict(left=left, right=right, common=common))
    if model.probe < H / 2:
        row['distal'] = distal(model, name, original['slices'][name]['distal'])
    return row


def _inventory(full, probe):
    loc = full['locations']
    core = loc['middle']['region']
    exit_id = loc['exit_middle']['opening']
    opened = probe < H / 2
    ids = {core, *(loc[s + '_recess']['region'] for s in SIDES)}
    if (
        None in ids
        or exit_id is None
        or len(ids) != full['regions']
        or len(ids) != (1 if opened else 3)
        or full['openings'] != 1
        or full['incidence'] != {i: [exit_id] if i == core else [] for i in ids}
        or any(
            loc[k]['region'] != core or loc['exit_' + k]['opening'] != exit_id
            for k in ('west', 'east', 'middle')
        )
    ):
        raise ArithmeticError('Unexpected inventory or exterior access')
    for s in SIDES:
        room = loc[s + '_recess']['region']
        if (
            loc[s + '_neck']['free'] != opened
            or loc[s + '_before']['region'] != (core if probe <= H / 2 else None)
            or loc[s + '_after']['region'] != (room if probe <= H / 2 else None)
        ):
            raise ArithmeticError('Unexpected ownership around the neck')


def reference(probe: F, *, previous: dict | None = None) -> dict:
    """Verify the whole paired box before reusing either single-end cap."""
    model = fixture('paired', probe)
    mirror = reflection(model)
    if previous is None:
        proof = topology_certificate(model)
    else:
        prior = fixture('paired', F(previous['probe_nm']))
        proof = reprobe_certificate(prior, previous['proof'], model)
    full, _ = _measure_with_context(model, positions(), end.REQUEST, proof=proof)
    _inventory(full, probe)
    original = end.read(probe)
    planes = end.PLANES if probe < H / 2 else ('neck',)
    return dict(
        schema='topomt.benchlab.paired-reference/1',
        protocol_sha256=PROTOCOL,
        terminal_sha256=end.DIGESTS[probe],
        probe_nm=str(probe),
        full=full,
        proof=proof,
        slices={k: _slice(model, proof, k, mirror, original) for k in planes},
    )


def read(probe: F) -> dict:
    """Bind the full proof and the source of the two congruent cut interiors."""
    row = _read(CASE / f'paired_{128 * probe}_reference_v1.json.gz', DIGESTS[probe])
    if (
        row['protocol_sha256'] != PROTOCOL
        or F(row['probe_nm']) != probe
        or row['terminal_sha256'] != end.DIGESTS[probe]
        or row['full']['model_sha256'] != fixture('paired', probe).digest
    ):
        raise ValueError('Unmatched paired reference')
    return row


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe_nm', type=F, choices=PROBES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--previous', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    previous = (
        json.loads(gzip.decompress(args.previous.read_bytes()))
        if args.previous
        else None
    )
    _write(args.output, reference(args.probe_nm, previous=previous))
