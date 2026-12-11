"""Independently check refined axial minima and the shifted chamber."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.adjacent_chamber_necks import adjacent_model
from devtools.benchlab.chamber_boundary_reference import _native, _serial_landmarks
from devtools.benchlab.chamber_boundary_sections import DIRECTIONS, serial_model
from devtools.benchlab.chamber_minimum_refinement import (
    ARCHIVE,
    INPUT,
    PROTOCOL,
    config,
    shifted_model,
)
from devtools.benchlab.elbow_evaluation import _four_distinct
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.offset_window_evaluation import _center_mouths
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import _squared, segment_is_free


def _neck_certificate(
    model: Model,
    axis: int,
    plane: Fraction,
    h: Fraction,
    *,
    axial_half_width: Fraction | None = None,
) -> dict:
    """Prove the unique local minimum using tiled coverage and the axial line."""
    xyz = [Fraction()] * 3
    xyz[axis] = plane
    center = point(xyz)
    transverse = [i for i in range(3) if i != axis]
    radii = {a.center: a.radius for a in model.atoms}
    faces = []
    for across, along in (transverse, transverse[::-1]):
        for sign in (-1, 1):
            owner = list(center)
            owner[across] = sign * h
            edge = []
            for side in (-1, 1):
                corner = list(center)
                corner[across] = sign * h / 2
                corner[along] = side * h / 2
                edge.append(point(corner))
            faces.append((point(owner), (center, *edge)))
    critical = min(h - radii[owner] for owner, _ in faces)
    if any(
        _squared(vertex, owner) > (radii[owner] + critical) ** 2
        for owner, triangle in faces
        for vertex in triangle
    ):
        raise ArithmeticError(
            'The expanded balls do not cover the reference sleeve at contact'
        )
    span = h / 4 if axial_half_width is None else axial_half_width
    if span <= 0:
        raise ValueError('The axial certificate needs a nonzero neighborhood')
    touching = []
    for atom in model.atoms:
        axial = atom.center[axis]
        nearest = list(center)
        nearest[axis] = min(max(axial, plane - span), plane + span)
        margin = _squared(point(nearest), atom.center) - (atom.radius + critical) ** 2
        if margin == 0 and axial == plane:
            touching.append(atom.source_id)
        elif margin <= 0:
            raise ArithmeticError(
                'The reference axis is obstructed away from the defining plane'
            )
    if not touching:
        raise ArithmeticError('The reference minimum requires axial contact')
    return dict(
        distance_nm=str(abs(plane)),
        contact_radius_nm=str(critical),
        checked_neighborhood_nm=[str(abs(plane) - span), str(abs(plane) + span)],
        contact_atoms=sorted(touching),
    )


def _covered_rectangle(
    rectangle: tuple[Fraction, Fraction, Fraction, Fraction],
    disks: list[tuple[Fraction, Fraction, Fraction]],
    remaining: int = 8,
) -> bool:
    """Prove every tile lies inside at least one of its coplanar disks."""
    a, b, c, d = rectangle
    if any(
        max((a - x) ** 2, (b - x) ** 2) + max((c - y) ** 2, (d - y) ** 2) <= r**2
        for x, y, r in disks
    ):
        return True
    if not remaining:
        return False
    u, v = (a + b) / 2, (c + d) / 2
    return all(
        _covered_rectangle((left, right, bottom, top), disks, remaining - 1)
        for left, right in ((a, u), (u, b))
        for bottom, top in ((c, v), (v, d))
    )


def _transverse_certificate(
    model: Model, axis: int, plane: Fraction, h: Fraction
) -> dict:
    """Prove location when a coplanar wall atom has shifted within the section."""
    u, v = [i for i in range(3) if i != axis]
    in_plane = [a for a in model.atoms if a.center[axis] == plane]
    below, above = h / 2, h / 2 + h / 32
    inside, outside = h / 8, h / 2
    outer_strips = [
        (-outside, -inside, -outside, outside),
        (inside, outside, -outside, outside),
        (-inside, inside, -outside, -inside),
        (-inside, inside, inside, outside),
    ]
    lower_disks = [(a.center[u], a.center[v], a.radius + below) for a in in_plane]
    upper_disks = [(a.center[u], a.center[v], a.radius + above) for a in in_plane]
    if not all(_covered_rectangle(strip, lower_disks) for strip in outer_strips):
        raise ArithmeticError('The outer sleeve is not covered at the lower radius')
    if not _covered_rectangle((-outside, outside, -outside, outside), upper_disks):
        raise ArithmeticError('The full sleeve is not covered at the upper radius')
    # A strict witness at the lower radius puts every maximizer in the inner square.
    cfg = config()
    witness = [Fraction()] * 3
    witness[axis] = plane
    witness[0] = Fraction(cfg['east_shift_nm']) / 2
    if any(
        _squared(point(witness), a.center) <= (a.radius + below) ** 2 for a in in_plane
    ):
        raise ArithmeticError('The lower reference witness is blocked')
    span = h / 4
    zero = Fraction()
    for a in model.atoms:
        if a.center[axis] == plane:
            continue
        axial = max(abs(a.center[axis] - plane) - span, zero)
        lateral = sum(max(abs(a.center[i]) - inside, zero) ** 2 for i in (u, v))
        if axial**2 + lateral <= (a.radius + above) ** 2:
            raise ArithmeticError('An off-plane atom can affect a maximizer')
    # All coplanar distances at a maximizing lateral point grow strictly
    # away from the defining plane. Off-plane atoms stay beyond the upper bound.
    return dict(
        distance_nm=str(abs(plane)),
        contact_radius_bounds_nm=[str(below), str(above)],
        checked_neighborhood_nm=[str(abs(plane) - span), str(abs(plane) + span)],
        establishing_point_nm=list(map(str, witness)),
    )


def _exact_positions(name: str, source: Model, h: Fraction) -> dict:
    if not isinstance(source.domain, Box):
        raise ValueError('The reference needs a box hull')
    shift = Fraction(config()['east_shift_nm'])
    cases = {}
    for arm, (axis, sign) in DIRECTIONS.items():
        end = source.domain.upper[axis] if sign > 0 else -source.domain.lower[axis]
        planes = [h * i for i in range(1, int(end / h))]
        if name == 'shifted' and arm == 'east':
            planes[0] += shift
        certify = (
            _transverse_certificate
            if name == 'shifted' and axis == 1
            else _neck_certificate
        )
        cases[arm] = [certify(source, axis, sign * p, h) for p in planes]
    return cases


def _compare(arm: dict, targets: list[dict]) -> dict:
    matched = set()
    rows = []
    for row in arm['minima']:
        left, right = map(Fraction, row['flanks_nm'])
        possible = [v for v in targets if left < Fraction(v['distance_nm']) < right]
        if len(possible) == 1:
            (target,) = possible
            value = Fraction(target['distance_nm'])
            a, b = map(Fraction, target['checked_neighborhood_nm'])
            retained = any(
                Fraction(a) <= value <= Fraction(b) for a, b in row['enclosures_nm']
            )
            qualifies = a <= left < right <= b
            if qualifies and retained:
                matched.add(target['distance_nm'])
            enclosure = list(map(Fraction, row['history'][-1]['enclosure_nm']))
            rows.append(
                dict(
                    reference_nm=str(value),
                    flanks_qualified=qualifies,
                    contains_reference=retained,
                    width_nm=str(enclosure[1] - enclosure[0]),
                    accepted=qualifies and retained,
                    status=row['status'],
                )
            )
        else:
            rows.append(dict(accepted=False, status='unmatched_bracket'))
    return dict(
        rows=rows,
        missing=[v['distance_nm'] for v in targets if v['distance_nm'] not in matched],
    )


def _shifted_hull(source: Model) -> dict:
    box, tips, windows = _serial_landmarks(source)
    dx = Fraction(config()['east_shift_nm'])
    windows['east'] = point((box.upper[0] + dx, 0, 0))
    chamber_box = Box(box.lower, point((box.upper[0] + dx, *box.upper[1:])))
    paths = {
        name: segment_is_free(source, tips['center'], tips[name]) for name in DIRECTIONS
    }
    chamber = _measure(replace(source, domain=chamber_box), windows)
    hull = _measure(source, tips)
    native = _native(source, tips)
    return dict(
        central=chamber,
        hull=hull,
        dfnd=native,
        center_to_mouth_paths=paths,
        geometry_qualified=all(paths.values())
        and _four_distinct(chamber)
        and _center_mouths(hull),
        native_agrees=native['center_reaches_all_mouths']
        and sorted(native['openings']) == sorted(map(len, hull['incidence'].values())),
    )


def evaluate(predictions: Path) -> dict:
    """Compare the frozen intervals with independently certified minima."""
    raw = predictions.read_bytes()
    archive = json.loads(gzip.decompress(raw))
    if (
        archive['input_sha256'],
        archive['protocol_sha256'],
        archive['source_scan_sha256'],
    ) != (INPUT, PROTOCOL, ARCHIVE):
        raise ValueError('The refinement differs from the registered protocol')
    h = 64 * Fraction(archive['target_width_nm'])
    held_out = shifted_model(h)
    cases = {}
    for name, source in (
        ('serial', serial_model()),
        ('adjacent', adjacent_model()),
        ('shifted', held_out),
    ):
        row = archive['cases'][name]
        if row['model_sha256'] != source.digest:
            raise ValueError('The refinement and its reference require the same model')
        targets = _exact_positions(name, source, h)
        phases = {
            phase: {arm: _compare(ar, targets[arm]) for arm, ar in arms.items()}
            for phase, arms in row['phases'].items()
        }
        cases[name] = dict(targets=targets, phases=phases)
    return dict(
        schema='topomt.benchlab.clearance-minimum-refinement.reference/1',
        predictions_sha256=sha256(raw).hexdigest(),
        cases=cases,
        held_out_hull=_shifted_hull(held_out),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('predictions', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, evaluate(args.predictions))
