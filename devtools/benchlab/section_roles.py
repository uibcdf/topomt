"""Check connected cross sections against fixed landmarks and public DFND owners."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from time import process_time

from devtools.benchlab.aperture import Sections
from devtools.benchlab.aperture_study import _record, normal, sample
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.chamber_arm_reference import H, reserved_model
from devtools.benchlab.chamber_boundary_area import area_bounds
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.benchlab.probe_radius_tree import _opening_id
from devtools.benchlab.window_shape import CASE, PROBE, matched
from devtools.benchlab.window_sides import tube
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.api import _topography_from_dfnd_result

PROTOCOL = '1e8a6a8145ccf21b9fc24a0cebabc4b1cb5e22e311a56d7f0265d2cf19d9d775'
WINDOWS = {'uniform': None, 'taper': 8, 'extended': 16, 'both': 16}
LAYERS = (8, 16, 24, 32)


def models() -> dict[str, Model]:
    """Read the same uniform, tapered and paired extended controls as before."""
    if (
        sha256((CASE / 'section_roles_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Changed section protocol')
    pair = matched()
    return dict(
        uniform=tube(),
        taper=reserved_model('taper'),
        extended=pair['extended'],
        both=pair['both'],
    )


def grids() -> dict[str, list[int]]:
    """Return stations on the common h/8 lattice with both endpoints."""
    result = {}
    for name, step in (('coarse', 4), ('fine', 2)):
        result[name] = list(range(0, 33, step))
        result[name + '_shifted'] = [0, *range(step // 2, 32, step), 32]
    return result


def candidates(intervals: dict[int, list[str]]) -> list[int]:
    """Return every station that can attain the minimum given the enclosures."""
    upper = min(F(pair[1]) for pair in intervals.values())
    return sorted(i for i, pair in intervals.items() if F(pair[0]) <= upper)


def layer_radius(m: Model, i: int) -> F | None:
    """Derive the centered disk at a positive layer from cardinal wall sites."""
    if i not in LAYERS:
        return None
    x = i * H / 8
    cardinal = {}
    for atom in m.atoms:
        u, y, z = atom.center
        reach = atom.radius + m.probe
        if u != x:
            if abs(u - x) <= reach:
                raise ValueError('Adjacent layer reaches this plane')
        elif (y, z) in ((H, 0), (-H, 0), (0, H), (0, -H)):
            cardinal[y, z] = H - reach
        elif y * y + z * z < (reach + H / 2) ** 2:
            raise ValueError('Unexpected obstacle in the central disk')
    if len(cardinal) != 4 or not 0 < min(cardinal.values()) < H / 2:
        raise ValueError('Unverified cardinal support')
    return min(cardinal.values())


def _public(model, expected, start, end):
    network, result = native_result(model, backend='python')
    topo = _topography_from_dfnd_result(None, network, result)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    counts = dict(_check_public(topo, data.dfn.region_graph))
    if counts != {'channel': 1, 'mouth': expected}:
        raise ArithmeticError('Unexpected public family or mouth count')
    (channel,) = topo.get_features(by='type', value='channel')
    depth = topo.get_feature_depth_profile(channel.feature_id)
    a, b = [
        locate_anchor(data, puw.quantity(list(p), 'nm'), backend='python')
        for p in (start, end)
    ]
    east = _opening_id(b)
    if (
        a['component_id'] != depth['component_id']
        or b['component_id'] != depth['component_id']
        or east not in depth['openings']
        or not depth['openings'][east]['mouth_id']
    ):
        raise ArithmeticError('East mouth not on the axial component')
    return dict(
        counts=counts,
        backend='python',
        connectivity_policy=data.dfn.query.connectivity_policy,
        parent=channel.feature_id,
        component_key=depth['component_key'],
        result_key=depth['result_key'],
        region_count=len(depth['regions']),
        max_depth_hops=depth['max_depth_hops'],
        deepest_region_ids=depth['deepest_region_ids'],
        east_opening_id=east,
        east_mouth_id=depth['openings'][east]['mouth_id'],
        east_patch_ids=depth['openings'][east]['patch_ids'],
    )


def _cut(solver, stations, i):
    p = stations[i]['position']
    n = normal(stations, i, 4)
    if n != (1, 0, 0) or n != normal(stations, i, 8):
        raise ArithmeticError('Inconsistent secant')
    cut = solver.cut(p, n)
    if cut.selected is None or cut.disk.lower <= 0:
        raise ArithmeticError('Missing positive axial aperture')
    # The independent checker integrates all free pieces in the rectangle.
    lo, hi = area_bounds(solver.model, cut.polygon, depth=10)
    if (
        sum(c.area.upper for c in cut.parts) < lo
        or sum(c.area.lower for c in cut.parts) > hi
    ):
        raise ArithmeticError('Whole plane area disagrees with box subdivision')
    radius = layer_radius(solver.model, i)
    if radius is not None and not cut.disk.lower <= radius <= cut.disk.upper:
        raise ArithmeticError('Centered disk disagrees with cardinal clearance')
    return dict(
        **_record(cut),
        box_area_nm2=[str(lo), str(hi)],
        reference_radius_nm=None if radius is None else str(radius),
    )


def _area(cut):
    return cut['parts'][cut['selected']]['area_nm2']


def inspect_model(name: str, model: Model) -> dict:
    """Measure one straight arm, preserving ties on every registered grid."""
    start, end = point((0, 0, 0)), point((4 * H, 0, 0))
    if (
        model.probe != PROBE
        or not isinstance(model.domain, Box)
        or model.domain.upper[0] != end[0]
        or not segment_is_free(model, start, end)
    ):
        raise ValueError('Invalid source or obstructed axis')
    public = _public(model, 2 if name == 'uniform' else 4, start, end)
    stations = sample([start, end], 32)
    solver = Sections(model)
    cuts = [_cut(solver, stations, i) for i in range(33)]
    minima = {
        label: dict(
            area=candidates({i: _area(cuts[i]) for i in indices}),
            radius=candidates({i: cuts[i]['disk_nm'] for i in indices}),
        )
        for label, indices in grids().items()
    }
    return dict(
        model_sha256=model.digest,
        model=model.to_record(),
        public=public,
        cuts=cuts,
        minima=minima,
        window=WINDOWS[name],
        outlet=32,
        distal=24 if name == 'both' else None,
    )


def _check_layers(cases):
    area = {
        n: {j: tuple(map(F, _area(c['cuts'][j]))) for j in LAYERS}
        for n, c in cases.items()
    }
    uniform = area['uniform'].values()
    if max(p[0] for p in uniform) > min(p[1] for p in uniform):
        raise ArithmeticError('Uniform layer areas differ')
    taper = area['taper']
    if not all(taper[i][0] > taper[i + 8][1] for i in LAYERS[:-1]):
        raise ArithmeticError('Layer areas do not decrease along the taper')
    for i in LAYERS:
        a, b = area['extended'][i], area['both'][i]
        if i == 24:
            if b[1] >= a[0]:
                raise ArithmeticError('Distal constriction is missing')
        elif max(a[0], b[0]) > min(a[1], b[1]):
            raise ArithmeticError('Distal alteration changed another layer')


@attributed('geometry', route='benchlab')
def replay() -> dict:
    """Run the four checked constructions under their original probe."""
    cases = {}
    for name, source in models().items():
        cases[name] = inspect_model(name, source)
        print(name, cases[name]['minima'], round(process_time(), 2), flush=True)
    _check_layers(cases)
    return dict(
        schema='topomt.benchlab.section-roles/1',
        protocol_sha256=PROTOCOL,
        length_unit='nm',
        area_unit='nm**2',
        probe_nm=str(PROBE),
        step_nm=str(H / 8),
        grids=grids(),
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, replay())
