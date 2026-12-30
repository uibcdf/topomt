"""Check a trench's terminal continuation against genuine recessed interiors."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab import slotted_trench, terminal_recess
from devtools.benchlab import slotted_trench_reference as ref
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.partly_covered_groove import _face_margin, _grids
from devtools.benchlab.static_morphology_closeout import (
    LINEAGE,
    _sum_volumes,
    coverage_bounds,
)
from devtools.benchlab.well_collar import _overlap
from devtools.benchlab.wet_morphology_controls import development_shape
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from topomt import pyunitwizard as puw

PROTOCOL = '4752ae8e00d7dfc8a7f29130f66b27193827399600dc0cc5663ad1caebc51e13'
CLOSEOUT = {
    'shallow': '7654ee4c6c1f169ac57a1855436d522d70708b17935a2bae8d36661bf75b773c',
    'deep': '8013600167331555cb1941804f5d925c55cc639084d0fd70503601b1e54b1812',
    'boundary': 'fc20ebd6a08def8b703cdeb71a72d6104bb6d43f589b3184705df42d5b50e472',
}
CAP_CUT = F(37, 64)


def end_geometry(case: str, model: Model) -> dict:
    """Prove the extended strip and find the common cap-cut and fit limit."""
    if case not in CLOSEOUT or not isinstance(model.domain, Box):
        raise ValueError('Expected one of the three open box trenches')
    x_end, _, roof = model.domain.upper
    (atom_radius,) = {atom.radius for atom in model.atoms}
    expanded = atom_radius + model.probe
    extended = x_end - expanded
    grids = _grids(model)
    bounds = list(zip(model.domain.lower, model.domain.upper, strict=True))
    # A complete rectangular grid bounds the distance on every hull face
    # except the open roof. The covered faces also check the floor and banks
    # used in the strip's depth and half-depth width calculation.
    face_margins = [
        _face_margin(
            model,
            [grid for i, grid in enumerate(grids) if i != axis],
            axis,
            level,
            [bound for i, bound in enumerate(bounds) if i != axis],
        )
        for axis, (lo, hi) in enumerate(bounds)
        for level in ((lo, hi) if axis != 2 else (lo,))
    ]
    if min(face_margins) <= 0 or grids[0][0] != -x_end:
        raise ArithmeticError('The side and end faces must be covered')

    ya, yb = max(pairwise(grids[1]), key=lambda p: (p[1] - p[0], -abs(p[1] + p[0])))
    za, zb = max(pairwise(grids[2]), key=lambda p: (p[1] - p[0], p[0]))
    y, z = (ya + yb) / 2, (za + zb) / 2
    dy, dz = (yb - ya) / 2, (zb - za) / 2
    roof_at_cap = (x_end - CAP_CUT) ** 2 + dy**2
    cap_limit = roof_at_cap + dz**2
    if not roof_at_cap < expanded**2 < cap_limit:
        raise ArithmeticError('The cap needs a free interior and no roof exit')

    strip = ref.strip(case, model.probe)
    d_min, d_max = map(F, strip['depth_nm'])
    w_min, w_max = map(F, strip['width_nm'])
    original = F(strip['length_nm']) / 2
    # A center at half depth clears the floor and both banks throughout
    # the open strip. The end planes may have contact at its endpoints.
    ymin, ymax = bounds[1]
    if (
        not original < extended < CAP_CUT
        or min(roof - d_max / 2, -ymin, ymax) <= expanded
        or any(
            abs(a.center[0]) != x_end
            and a.center[1] not in (ymin, ymax)
            and a.center[2]
            for a in model.atoms
        )
    ):
        raise ArithmeticError('The added course has no checked middle line')

    routes = []
    stations: list[tuple[F, F, F]] = []
    for sign in (-1, 1):
        at_cap = point((sign * CAP_CUT, y, z))
        beyond = point((sign * (CAP_CUT + ref.H / 16), y, z))
        band = point((sign * (extended + CAP_CUT) / 2, y, z))
        exit_point = point((*band[:2], roof))
        # Equality proves that the distance upper bound on the complete
        # distal side is attained at the cut even in the all-atom model.
        if min(_squared(at_cap, a.center) for a in model.atoms) != cap_limit or not (
            segment_is_free(model, beyond, band)
            and segment_is_free(model, band, exit_point)
        ):
            raise ArithmeticError('The terminal witness or its escape failed')
        routes.append([list(map(str, p)) for p in (beyond, band, exit_point)])
        stations.extend(
            (at_cap, point((sign * extended, y, z)), point((sign * original, y, z)))
        )
    return dict(
        original_half_nm=str(original),
        extended_half_nm=str(extended),
        cap_cut_nm=str(CAP_CUT),
        depth_nm=strip['depth_nm'],
        width_nm=strip['width_nm'],
        shape=development_shape((d_min, d_max), (w_min, w_max), 2 * extended > w_max),
        atom_radius_nm=str(atom_radius),
        other_face_margin_min_nm2=str(min(face_margins)),
        roof_cut_distance_bound_squared_nm2=str(roof_at_cap),
        terminal_limit_squared_nm2=str(cap_limit),
        routes=routes,
        stations=[list(map(str, p)) for p in sorted(stations)],
    )


def _bands(topo, parent, geometry, openings, prior):
    stations = [point(tuple(map(F, xyz))) for xyz in geometry['stations']]
    report = topo.get_feature_joint_partition(
        parent,
        [(puw.quantity(list(p), 'nm'), (1, 0, 0)) for p in stations],
        include_volumes=True,
    )
    cuts = [F(p['offset_nm']) / p['normal'][0] for p in report['planes']]
    bands = {}
    for piece in report['parts'].values():
        sides = [side for _, side in sorted(zip(cuts, piece['sector'], strict=True))]
        i = sides.count(1)
        if sides != [1] * i + [-1] * (len(cuts) - i):
            raise ArithmeticError('The partition produced a non-longitudinal sector')
        bands.setdefault(i, []).append(piece)
    if (
        report['status'] != 'separating'
        or sorted(cuts) != [p[0] for p in stations]
        or set(bands) != set(range(7))
    ):
        raise ArithmeticError('The arrangement did not recover all seven sectors')

    def opening_ids(parts):
        return sorted({i for row in parts for i in row['opening_ids']})

    groups = [bands[0], bands[1], bands[2] + bands[3] + bands[4], bands[5], bands[6]]
    volume = [_sum_volumes(parts) for parts in groups]
    opening_rows = [opening_ids(parts) for parts in groups]
    total = _sum_volumes(list(report['parts'].values()))
    if (
        opening_rows != [[], openings, openings, openings, []]
        or not _overlap(volume[0], volume[4])
        or not _overlap(volume[1], volume[3])
        or not _overlap(total, prior['volume_nm3'])
        or not _overlap(_sum_volumes(bands[3]), prior['slab']['center_nm3'])
        or any(min(interval) <= 0 for interval in volume)
    ):
        raise ArithmeticError(
            'Volume, reflection or original opening incidence changed'
        )
    outside = _sum_volumes([p for rows in groups[:2] + groups[3:] for p in rows])
    return dict(
        partition_key=report['partition_key'],
        total_nm3=list(map(str, total)),
        band_volumes_nm3=[list(map(str, pair)) for pair in volume],
        band_opening_ids=opening_rows,
        sector_component_counts=[len(bands[i]) for i in range(7)],
        remaining_component_count=len(report['remaining_components']),
        **coverage_bounds(volume[2], outside, tuple(map(F, prior['volume_nm3']))),
    )


def study(case: str) -> dict:
    """Check analytic terminal evidence against a fresh public capture."""
    model = ref.fixture(case, ref.PROBES[0])
    expected, old = ref.read(case)[0], slotted_trench.read(case)[0]
    prior = _read(ref.CASE / f'closeout_{case}_v1.json.gz', CLOSEOUT[case])
    prior['volume_nm3'] = old['volume_nm3']
    geometry = end_geometry(case, model)
    topo, raw = terminal_recess._capture(model, 'python')
    state = _state(topo, raw)
    if state != old['state'] or state != prior['state']:
        raise ArithmeticError('The frozen wet, dry or public baseline changed')
    parent = prior['parent']
    openings = prior['opening_ids']
    if (
        geometry['shape'] != prior['local_shape']
        or geometry['depth_nm'] != expected['strip']['depth_nm']
    ):
        raise ArithmeticError('The extended comparison differs from the original strip')
    registry = topo.to_records()
    partition = _bands(topo, parent, geometry, openings, prior)
    restored = _restore(topo)
    observations = []
    for view in (topo, restored):
        samples = []
        for route in geometry['routes']:
            for station in route[:2]:
                (row,) = view.get_probe_access_profile(
                    puw.quantity(list(map(F, station)), 'nm'), backend='python'
                )['samples']
                observed = dict(
                    fit=row['fit'],
                    access=row['access'],
                    owner=row['feature_id'],
                    openings=sorted(row['openings']),
                )
                if observed != dict(
                    fit='free', access='open', owner=parent, openings=openings
                ):
                    raise ArithmeticError(
                        'A terminal witness changed parent or opening'
                    )
                samples.append(observed)
        observations.append(samples)
    if (
        observations[0] != observations[1]
        or registry != restored.to_records()
        or (registry != topo.to_records() or _state(topo, raw) != state)
    ):
        raise ArithmeticError('The terminal study changed the native or public result')
    return dict(
        case=case,
        probe_nm=str(model.probe),
        model_sha256=model.digest,
        closeout_sha256=CLOSEOUT[case],
        state=state,
        geometry=geometry,
        partition=partition,
        observations=observations[0],
    )


def recess_comparison() -> dict:
    """Check true surviving recesses and the symmetry of the paired controls."""
    cases = {}
    for case, digest in LINEAGE.items():
        record = _read(
            terminal_recess.lateral.CASE / f'{case}_radius_lineage_v1.json.gz', digest
        )
        base, middle, closure = record['levels']
        geometries = closure['geometry']
        ids = {room['feature_id'] for room in geometries.values()}
        openings = base['geometry']['opening_ids']
        if (
            [F(row['probe_nm']) for row in record['levels']]
            != [F(3, 32), F(7, 64), F(1, 8)]
            or len(ids) != (1 if case == 'lateral' else 2)
            or len(openings) != 1
            or closure['witnesses']['course']['opening_ids'] != openings
            or base['geometry']['rooms'].keys() != geometries.keys()
            or middle['geometry']['rooms'].keys() != geometries.keys()
            or any(
                room['fit_at_neck'] != 'contact'
                or room['free_planar_patches']
                or room['opening_ids']
                or F(room['volume_nm3'][0]) <= 0
                or not room['surviving']
                for room in geometries.values()
            )
            or record['public_sweep']['status'] != 'bracketed'
        ):
            raise ArithmeticError(
                'A reserved recess lost its independent closure evidence'
            )
        if case == 'paired' and any(
            len({tuple(row['volume_nm3']) for row in group.values()}) != 1
            for group in (
                base['geometry']['rooms'],
                middle['geometry']['rooms'],
                geometries,
            )
        ):
            raise ArithmeticError(
                'The paired recesses lost their verified equal volumes'
            )
        cases[case] = dict(
            receipt_sha256=digest,
            closure_nm=closure['probe_nm'],
            original_openings=openings,
            interiors=geometries,
        )
    return cases


def main() -> None:
    """Write one reserved comparison to a new receipt."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=(*CLOSEOUT, 'recesses'))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new destination')
    protocol = ref.ROOT / 'devguide/DFND/trench_ends_protocol.md'
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The reserved protocol changed')
    data = recess_comparison() if args.case == 'recesses' else study(args.case)
    _write(
        args.output,
        dict(data, schema='topomt.benchlab.trench-ends/1', protocol_sha256=PROTOCOL),
    )


if __name__ == '__main__':
    main()
