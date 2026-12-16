"""Compare projected and directly visible boundaries in the fixed synthetic cases."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import opening_shape, single_opening
from devtools.benchlab import square_window_reference as prism
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.boundary_projection import AXES, projection, view
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_exit_reference import (
    GROOVE,
    TUBE,
    nm,
    station_positions,
    tube_path,
)
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.shape_bounds import clearance
from devtools.benchlab.wall_fraction import PAIR
from devtools.benchlab.wall_sections import _interval, _prepare
from devtools.reference_validator.verify.geometry import point_is_free
from topomt._ackredit import attributed

FRACTIONS = '100854ea86aa5dc3333692f2ab075b85d45e0cae466967204af9720c81bb9cd7'
PROTOCOL = '9849f0954881ba1e14cefab91f5fae8d21020372ef84ef8875d22d0270981763'
CASES = (*PAIR, single_opening.WELL, GROOVE, TUBE)


@attributed('dfnd', route='benchlab')
def measure(case: str) -> dict:
    """Measure one strict graph against the matching whole-area receipt."""
    saved = _read(prism.CASE / 'wall_fraction_v1.json.gz', FRACTIONS)
    directions = AXES.copy()
    if case in PAIR:
        model = prism.model(case)
        data = native_data(model, backend='python')
        (row,) = (
            r for r in saved['profiles'] if r['variant'] == case and r['probe_A'] == 0.4
        )
        if row['model_sha256'] != model.digest:
            raise ValueError('Different prism input')
        whole = row['whole']
        center = whole['center_nm']
        directions['xyz'] = (1, 1, 1)
        positions = [(F(), F(), F(3, 4))]
    else:
        (whole,) = (
            r for r in saved['controls'] if r['case'] == case and r['probe_A'] == 1.4
        )
        model, topo, source = opening_shape.receive(case, 1.4, 'python')
        data = getattr(topo, 'dfnd')
        earlier = _read(opening_shape.archive(case, 1.4), whole['sha256'])
        if earlier['source'] != source:
            raise ValueError('Different source for the opening survey')
        center = earlier['parents'][whole['parent']]['shape']['center_nm']
        if case == TUBE:
            positions = station_positions(TUBE, tube_path(model))
        else:
            height = max(a.center[2] for a in model.atoms) - nm(0.5)
            positions = [(x, F(), height) for x, _, _ in station_positions(GROOVE, [])]
    cells = _prepare(model, data)
    projected = {key: projection(model, cells, d) for key, d in directions.items()}
    for field in ('wall_nm2', 'hull_nm2'):
        total = _interval(whole[field])
        parts = [_interval(projected[k][field]) for k in AXES]
        # For any unit normal the sum of absolute components lies in [1,sqrt(3)].
        if (
            sum(p.upper for p in parts) < total.lower
            or sum(p.lower for p in parts) ** 2 > 3 * total.upper**2
            or any(_interval(p[field]).lower > total.upper for p in projected.values())
        ):
            raise ArithmeticError('Projection inconsistent with the unprojected area')
    status = clearance(model, center)
    origin = tuple((F(lo) + F(hi)) / 2 for lo, hi in center)
    return dict(
        model_sha256=model.digest,
        probe_nm=str(model.probe),
        projected=projected,
        center_status=status,
        centroid=view(model, origin) if status == 'free' else None,
        stations=[
            view(model, p)
            if point_is_free(model, p)
            else dict(point_nm=list(map(str, p)), blocked=True)
            for p in positions
        ],
    )


@attributed('geometry', route='benchlab', retain=False)
def shell_views() -> list[dict]:
    """Keep the independent shell controls separate from the DFND projections."""
    models, positions = single_opening._reference(single_opening.SHELL)
    return [
        dict(
            model_sha256=m.digest,
            probe_nm=str(m.probe),
            origin=view(m, positions['origin']),
        )
        for m in models
    ]


def survey() -> dict:
    """Run the fixed projection and visibility tests on a single worker."""
    if (
        sha256((prism.CASE / 'directions_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Different directional protocol')
    profiles = {}
    for case in CASES:
        profiles[case] = measure(case)
        print(case, flush=True)
    return dict(
        schema='topomt.benchlab.directions/1',
        protocol_sha256=PROTOCOL,
        fractions_sha256=FRACTIONS,
        profiles=profiles,
        shell=shell_views(),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new destination')
    _write(args.output, survey())
