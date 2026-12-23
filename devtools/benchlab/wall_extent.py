"""Bound paired wall extent and the enclosed fraction of the matched bent cut."""

import argparse
from collections.abc import Iterable, Sequence
from dataclasses import replace
from fractions import Fraction as F
from itertools import pairwise, product
from pathlib import Path
from typing import Literal

import numpy as np

from devtools.benchlab.curved_depressions import COURSE, PITCH, PROBES, fixture
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.opposing_walls import _roof_limit
from devtools.benchlab.partly_covered_groove import _face_margin, _grids
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.well_collar import _bounds, build_network
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import contains
from topomt.dfnd import DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result

SAMPLES = (1.4, 2.2, 3.4, 4.6, 5.5, 5.85, 5.851, 6.0, 6.075)
DETAIL = {1.4: 4, 5.851: 7, 6.0: 7, 6.075: 7}
Bounds = tuple[F, F]


def _union(parts: Iterable[Bounds]) -> list[Bounds]:
    merged: list[Bounds] = []
    for lo, hi in sorted(parts):
        if lo > hi:
            continue
        if merged and lo <= merged[-1][1]:
            start, stop = merged[-1]
            merged[-1] = start, max(stop, hi)
        else:
            merged.append((lo, hi))
    return merged


def _gaps(parts: Iterable[Bounds], span: F) -> list[Bounds]:
    stops = [(F(0), F(0)), *_union(parts), (span, span)]
    return [(a[1], b[0]) for a, b in pairwise(stops) if a[1] < b[0]]


def _intersect(a: list[Bounds], b: list[Bounds]) -> list[Bounds]:
    i = j = 0
    common: list[Bounds] = []
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if lo < hi:
            common.append((lo, hi))
        if a[i][1] <= b[j][1]:
            i += 1
        else:
            j += 1
    return common


def _ray_atoms(
    atoms: list[tuple[F, F, F, F]], span: F, transverse: Bounds
) -> list[tuple[F, F, F]]:
    lo, hi = transverse
    selected = []
    for s, t, z, radius2 in atoms:
        remaining = radius2 - max(lo - t, F(0), t - hi) ** 2
        if remaining >= 0 and max(-s, F(0), s - span) ** 2 <= remaining:
            selected.append((s, z, remaining))
    return selected


def _clip_band(
    atoms: list[tuple[F, F, F]],
    span: F,
    band: Bounds,
    mode: Literal['all', 'mid', 'any'],
) -> list[Bounds]:
    """Project the portion of the ball swept by a bounded transverse ray."""
    z0, z1 = band
    mid = (z0 + z1) / 2
    hits = []
    for s, z, remaining in atoms:
        if mode == 'all':
            dz = max(abs(z0 - z), abs(z1 - z))
        elif mode == 'mid':
            dz = abs(mid - z)
        else:
            dz = max(z0 - z, F(0), z - z1)
        reach2 = remaining - dz**2
        if reach2 < 0:
            continue
        root = _sqrt(reach2, 64)
        distance = root.lower if mode == 'all' else root.upper
        hits.append((max(F(0), s - distance), min(span, s + distance)))
    return _union(hits)


def paired_bands(
    model: Model, course: Sequence[Bounds], bands: Sequence[Bounds], reach: F
) -> list[dict]:
    """Bound arclength with a free center and two wall hits at every band height.

    All ray endpoints must belong to the convex domain. Values certify the
    designated course, reach and slabs. Adjacent legs use their own normal.
    """
    if reach <= 0 or len(course) < 2 or any(lo >= hi for lo, hi in bands):
        raise ValueError('Expected a course, positive reach and ordered heights')
    rows: list[dict] = [dict(height_nm=list(map(str, band)), legs=[]) for band in bands]
    for a, b in pairwise(course):
        x, y = b[0] - a[0], b[1] - a[1]
        length = _sqrt(x * x + y * y, 96)
        if length.lower != length.upper or length.lower == 0:
            raise ValueError('Use nonzero segments with rational length')
        span = length.lower
        u, v = x / span, y / span
        atoms = []
        for atom in model.atoms:
            x, y, z = atom.center
            x, y = x - a[0], y - a[1]
            atoms.append(
                (x * u + y * v, y * u - x * v, z, (atom.radius + model.probe) ** 2)
            )
        center = _ray_atoms(atoms, span, (F(0), F(0)))
        negative = _ray_atoms(atoms, span, (-reach, F(0)))
        positive = _ray_atoms(atoms, span, (F(0), reach))
        for band, row in zip(bands, rows, strict=True):
            if not all(
                contains(model.domain, point((x - t * v, y + t * u, z)))
                for (x, y), t, z in product((a, b), (-reach, reach), band)
            ):
                raise ValueError('The transverse rays leave the specified hull')
            free = _gaps(_clip_band(center, span, band, 'any'), span)
            left = _clip_band(negative, span, band, 'all')
            right = _clip_band(positive, span, band, 'all')
            guaranteed = _intersect(_intersect(left, right), free)
            # A necessary condition for coverage at every height is a
            # free center and two wall hits at the band midpoint.
            l_mid = _clip_band(negative, span, band, 'mid')
            r_mid = _clip_band(positive, span, band, 'mid')
            mid = (band[0] + band[1]) / 2
            free_upper = _gaps(_clip_band(center, span, (mid, mid), 'all'), span)
            upper = _intersect(_intersect(l_mid, r_mid), free_upper)
            row['legs'].append(
                dict(
                    length_nm=str(span),
                    guaranteed_intervals_nm=[
                        list(map(str, part)) for part in guaranteed
                    ],
                    paired_length_nm=[
                        str(sum(hi - lo for lo, hi in parts))
                        for parts in (guaranteed, upper)
                    ],
                )
            )
    for row in rows:
        row['paired_length_nm'] = [
            str(sum(F(leg['paired_length_nm'][i]) for leg in row['legs']))
            for i in (0, 1)
        ]
    return rows


def free_volume(model: Model, depth: int) -> Bounds:
    """Enclose fit volume using exact dyadic boxes on the matched lattice."""
    if not isinstance(model.domain, Box) or not 0 <= depth <= 10:
        raise ValueError('Expected a lattice box and a depth from zero through ten')
    if any(
        x % PITCH for p in (model.domain.lower, model.domain.upper) for x in p
    ) or any(x % PITCH for atom in model.atoms for x in atom.center):
        raise ValueError('The box and sphere centers must lie on the original lattice')
    stride = 2**depth
    tick = PITCH / stride
    centers = np.array(
        [tuple(int(x / tick) for x in a.center) for a in model.atoms], dtype=np.int64
    )
    max_tick = max(
        abs(int(x / tick))
        for p in (*model.domain.vertices, *(a.center for a in model.atoms))
        for x in p
    )
    r2 = [((a.radius + model.probe) / tick) ** 2 for a in model.atoms]
    if 12 * max_tick**2 >= 2**62 or any(r >= 2**62 for r in r2):
        raise ValueError(
            'The exact integer box test exceeds its supported coordinate range'
        )
    limits = np.array([int(r) for r in r2], dtype=np.int64)
    children = np.array(list(product((0, 1), repeat=3)), dtype=np.int64)
    axes = [
        range(int(lo / tick), int(hi / tick), stride)
        for lo, hi in zip(model.domain.lower, model.domain.upper, strict=True)
    ]
    counted = undecided = 0
    for start in product(*axes):
        lo = np.array(start, dtype=np.int64)
        min_d2 = np.sum(
            np.maximum(np.maximum(lo - centers, centers - lo - stride), 0) ** 2, axis=1
        )
        candidates = min_d2 <= limits
        c, r = centers[candidates], limits[candidates]
        boxes = lo[None, :]
        side = stride
        while len(boxes):
            pending = []
            # Bound scratch even for the boxes near a threshold.
            for begin in range(0, len(boxes), 4096):
                subset = boxes[begin : begin + 4096]
                lower_distance = subset[:, None, :] - c
                upper_distance = lower_distance + side
                near = np.maximum(np.maximum(lower_distance, -upper_distance), 0)
                far = np.maximum(abs(lower_distance), abs(upper_distance))
                free = np.all(np.sum(near**2, axis=2) > r, axis=1)
                blocked = np.any(np.sum(far**2, axis=2) <= r, axis=1)
                counted += int(free.sum()) * side**3
                unknown = subset[~(free | blocked)]
                if side == 1:
                    undecided += len(unknown)
                elif len(unknown):
                    pending.append(unknown)
            if not pending:
                break
            side //= 2
            boxes = (np.concatenate(pending)[:, None, :] + side * children).reshape(
                -1, 3
            )
    return counted * tick**3, (counted + undecided) * tick**3


def _wall_extent(model: Model) -> list[dict]:
    _, _, z = _grids(model)
    step = PITCH / 4
    bands = [
        (z[0] + i * step, z[0] + (i + 1) * step)
        for i in range(int((z[-1] - z[0]) / step))
    ]
    records = []
    for factor in (F(1), F(3, 2)):
        reach = 2 * factor * model.probe
        rows = paired_bands(model, [(x, y) for x, y in COURSE], bands, reach)
        projected = [
            sum((step * F(row['paired_length_nm'][i]) for row in rows), F(0))
            for i in (0, 1)
        ]
        records.append(
            dict(
                probe_nm=str(model.probe),
                reach_nm=str(reach),
                model_sha256=model.digest,
                bands=rows,
                projected_support_nm2=list(map(str, projected)),
            )
        )
    return records


def _deep_volumes() -> list[dict]:
    source = fixture('deep')
    network = build_network(source)
    roof_limit, _ = _roof_limit(source)
    x, y, z = _grids(source)
    closed_at_start = (
        min(
            *(
                _face_margin(source, (y, z), 0, u, ((y[0], y[-1]), (z[0], z[-1])))
                for u in (x[0], x[-1])
            ),
            *(
                _face_margin(source, (x, z), 1, v, ((x[0], x[-1]), (z[0], z[-1])))
                for v in (y[0], y[-1])
            ),
            _face_margin(source, (x, y), 2, z[0], ((x[0], x[-1]), (y[0], y[-1]))),
        )
        > 0
    )
    initial: Bounds = F(0), F(0)
    initial_independent: Bounds | None = None
    previous: Bounds | None = None
    records = []
    for r in SAMPLES:
        # Parse the nominal Å value before the single rounding to nm.
        model = replace(source, probe=F(float(F(str(r)) / 10)))
        raw = network.get_topography(
            query=DFNDQuery(
                probe_radius=float(model.probe),
                connectivity_policy='shared_faces',
                dry_adjacency='positive_area',
            ),
            min_size=0,
            workers=1,
            backend='python',
        )
        topo = _topography_from_dfnd_result(None, network, raw)
        _check_model(getattr(topo, 'dfnd'), model)
        view = topo.get_center_volume_balance()
        parts = [row for row in view['components'].values() if row['opening_ids']]
        fit = _bounds(view['fit']['interval'], 'nm**3')
        enclosed = _bounds(view['enclosed']['interval'], 'nm**3')
        ocean = _bounds(view['ocean']['interval'], 'nm**3')
        if r == SAMPLES[0]:
            if len(parts) != 1 or len(view['components']) != 1 or fit[0] <= 0:
                raise ArithmeticError('The initial free set must be one open parent')
            initial = fit
        if previous is not None and fit[0] > previous[1]:
            raise ArithmeticError('The habitable volume grew at a larger probe radius')
        previous = fit
        roof_closed = (
            closed_at_start
            and (source.atoms[0].radius + model.probe) ** 2 >= roof_limit
        )
        if roof_closed and (parts or enclosed != fit or ocean != (0, 0)):
            raise ArithmeticError(
                'The public result disagrees with the closed hull proof'
            )
        row = dict(
            probe_angstrom=r,
            model_sha256=model.digest,
            fit_nm3=list(map(float, fit)),
            enclosed_nm3=list(map(float, enclosed)),
            ocean_nm3=list(map(float, ocean)),
            open_components=len(parts),
            enclosed_components=len(view['components']) - len(parts),
            enclosed_fraction=[
                float(enclosed[0] / initial[1]),
                float(enclosed[1] / initial[0]),
            ],
            hull_closed_certified=roof_closed,
        )
        if r in DETAIL:
            independent = free_volume(model, DETAIL[r])
            if not independent[0] <= fit[0] <= fit[1] <= independent[1]:
                raise ArithmeticError(
                    'The public volume lies outside the lattice-box bounds'
                )
            row['independent_fit_nm3'] = list(map(str, independent))
            if r == SAMPLES[0]:
                initial_independent = independent
            elif roof_closed and initial_independent is not None:
                row['independent_enclosed_fraction'] = [
                    str(independent[0] / initial_independent[1]),
                    str(independent[1] / initial_independent[0]),
                ]
        records.append(row)
    return records


def study() -> dict:
    """Replay continuous wall bands, public volumes and independent bounds."""
    return dict(
        schema='topomt.benchlab.wall-extent/1',
        walls={
            name: [
                row
                for probe in PROBES
                for row in _wall_extent(replace(fixture(name), probe=probe))
            ]
            for name in ('shallow', 'deep')
        },
        deep_volumes=_deep_volumes(),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
