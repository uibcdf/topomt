"""Test whether section anisotropy distinguishes chamber windows from throats."""

import argparse
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import branch_mesh, section_moments, two_offset_windows
from devtools.benchlab.chamber_anchor_sensitivity import internal_model
from devtools.benchlab.chamber_arm_reference import H
from devtools.benchlab.chamber_boundary_reference import _native, _serial_landmarks
from devtools.benchlab.chamber_boundary_sections import (
    DIRECTIONS,
    _nearby,
    _rectangle,
    serial_model,
)
from devtools.benchlab.chamber_closure_order import offset_model
from devtools.benchlab.crossing_area import areas
from devtools.benchlab.elbow_evaluation import _four_distinct
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.multiarm_chamber import CASE, reserve
from devtools.benchlab.neck_control_predictions import model
from devtools.benchlab.offset_window_evaluation import _center_mouths
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.unequal_necks import _bounds
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _exact, _Interval
from devtools.reference_validator.verify.geometry import contains, segment_is_free
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import ProbeAtlas

PROTOCOL = '390599ba7ddeef4183ef7ba93e5ab087fb8469c746d0c9a090bc68aabb335e3f'
PROBE = Fraction(3, 32)
DEPTH = 12


def matched() -> dict[str, Model]:
    """Cross proximal cap changes with the distal edit on the same long arm."""
    base = model('long_arm', float(PROBE))
    tight = serial_model()

    def edit(parent, sites, radius):
        if {
            a.center for a in parent.atoms if a.center in sites and a.radius == H / 2
        } != sites:
            raise ValueError('The registered wall sites or radii have changed')
        atoms = tuple(
            replace(a, radius=radius) if a.center in sites else a for a in parent.atoms
        )
        return replace(parent, atoms=atoms, source_sha256=PROTOCOL)

    caps = {point((H, 0, z)) for z in (-H, H)}
    return dict(
        baseline=base,
        tight=tight,
        extended=edit(base, caps, H / 4),
        both=edit(tight, caps, H / 4),
        one_side=edit(base, {point((H, -H, 0))}, Fraction(17, 128)),
    )


def choose(scores: list[_Interval | None]) -> tuple[str, list[int], int | None]:
    """Keep all possible minima in station order and flag conventional ties."""
    if not scores or None in scores:
        return 'unresolved', list(range(1, len(scores) + 1)), None
    values = [v for v in scores if v is not None]
    best = min(v.upper for v in values)
    possible = [i for i, v in enumerate(values, 1) if v.lower <= best]
    if len(possible) == 1:
        return 'strict', possible, possible[0]
    if all(values[i - 1] == _exact(0) for i in possible):
        return 'tie', possible, possible[0]
    return 'overlap', possible, None


def _record(value: _Interval) -> list[str]:
    return _bounds(value.lower, value.upper)


def _section(source, atlas, axis, station):
    half = H / 2
    corners = _rectangle(axis, station, half, half)
    if not all(contains(source.domain, p) for p in corners):
        raise ValueError('Square leaves the study hull')
    scaled = tuple(tuple(x * atlas.scale for x in p) for p in corners)
    patches = areas(atlas, scaled)
    row = dict(station_nm=str(station), patches=len(patches))
    if len(patches) != 1:
        return row, None
    (area,) = patches.values()
    u, v = [i for i in range(3) if i != axis]
    disks = []
    for atom in _nearby(source, corners, source.probe):
        q = (source.probe + atom.radius) ** 2 - (station - atom.center[axis]) ** 2
        if q > 0:
            disks.append((atom.center[u], atom.center[v], q))
    raw, box = section_moments.integrate(
        (-half, half, -half, half), tuple(disks), depth=DEPTH
    )
    if not agree(area, raw[0]):
        raise ArithmeticError('Planar integral and bounded area disagree')
    row.update(
        area_nm2=_record(area),
        tile_area_nm2=_record(raw[0]),
        disks_nm_nm_nm2=[list(map(str, d)) for d in sorted(disks)],
    )
    if box is None or max(map(abs, box)) >= half:
        return row, None
    score = section_moments.elongation(raw)
    if score is None:
        return row, None
    center = section_moments.quarter_turn(box, tuple(disks), half)
    if center is not None:
        if score.lower > 0:
            raise ArithmeticError('Symmetry and moment bounds disagree')
        score = _exact(0)
    row.update(
        support_box_nm=list(map(str, box)),
        centroid_nm=[_record(x / raw[0]) for x in raw[1:3]],
        quarter_turn_center_nm=list(map(str, center)) if center else None,
        elongation=_record(score),
    )
    return row, score


def predict(source: Model, arms: tuple[str, ...]) -> dict:
    """Scan whole lattice steps inside the hull without reading window labels."""
    if source.probe != PROBE or not isinstance(source.domain, Box):
        raise ValueError('The study needs the registered open probe and a box hull')
    atlas = ProbeAtlas(
        [a.center for a in source.atoms], [a.radius for a in source.atoms], source.probe
    )
    rows = {}
    for name in arms:
        axis, sign = DIRECTIONS[name]
        end = source.domain.upper[axis] if sign > 0 else -source.domain.lower[axis]
        sections: list[dict] = []
        scores: list[_Interval | None] = []
        while (len(sections) + 1) * H < end:
            row, score = _section(source, atlas, axis, sign * (len(sections) + 1) * H)
            sections.append(row)
            scores.append(score)
        rule, possible, selected = choose(scores)
        rows[name] = dict(
            sections=sections,
            rule=rule,
            possible_nm=[str(i * H) for i in possible],
            selected_nm=str(selected * H) if selected else None,
        )
    return dict(model_sha256=source.digest, arms=rows)


def _verify(source: Model, target: Fraction) -> dict:
    box, tips, windows = _serial_landmarks(source)
    box = Box(box.lower, point((target, *box.upper[1:])))
    windows['east'] = point((target, 0, 0))
    chamber = _measure(replace(source, domain=box), windows)
    hull = _measure(source, tips)
    paths = {n: segment_is_free(source, tips['center'], tips[n]) for n in DIRECTIONS}
    native = _native(source, tips)
    return dict(
        chamber=chamber,
        hull=hull,
        dfnd=native,
        open_paths=paths,
        qualified_geometry=all(paths.values())
        and _four_distinct(chamber)
        and _center_mouths(hull),
        native_agrees=native['center_reaches_all_mouths']
        and sorted(native['openings']) == sorted(map(len, hull['incidence'].values())),
    )


@attributed('geometry', route='benchlab', retain=False)
def predictions(controls: dict[str, Model]) -> dict:
    """Measure the registered sections, then compare with the construction."""
    if sha256((CASE / 'window_shape_protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Window shape protocol changed')
    cases = {name: predict(source, ('east',)) for name, source in controls.items()}
    cases['wide'] = predict(reserve(), ('east', 'north'))
    for name in ('original', *branch_mesh.spec()['single_insertions']):
        cases[name] = predict(branch_mesh.models(name)[0], ('east', 'north'))
    cases['internal'] = predict(internal_model(), ('east',))
    cases['displaced'] = predict(offset_model(), ('east',))
    cases['offset_pair'] = predict(
        two_offset_windows.model(float(PROBE)), ('east', 'west')
    )

    def distal(name):
        return cases[name]['arms']['east']['sections'][2]['area_nm2']

    for a, b in [('baseline', 'tight'), ('extended', 'both')]:
        if Fraction(distal(a)[0]) <= Fraction(distal(b)[1]):
            raise ArithmeticError('Distal narrowing was not confirmed')
    targets = {'extended': 2 * H, 'both': 2 * H, 'internal': 3 * H}
    for name, case in cases.items():
        for arm, row in case['arms'].items():
            row['construction_nm'] = str(
                2 * H if arm == 'north' else targets.get(name, H)
            )
            row['matches'] = (
                row['selected_nm'] == row['construction_nm']
                if row['selected_nm']
                else None
            )
    return cases


@attributed('dfnd', route='benchlab')
def run() -> dict:
    """Check the five matched systems against the independent topology solver."""
    controls = matched()
    cases = predictions(controls)
    checks = {
        name: _verify(m, Fraction(cases[name]['arms']['east']['construction_nm']))
        for name, m in controls.items()
    }
    return dict(
        schema='topomt.benchlab.window-shape/1',
        protocol_sha256=PROTOCOL,
        probe_nm=str(PROBE),
        depth=DEPTH,
        cases=cases,
        checks=checks,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, run())
