"""Check alternative routes between two fixed windows of a simple cubic lattice."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

from devtools.benchlab.corridor_bins import _check_sum, _record, partition, visits
from devtools.benchlab.corridor_path import trace
from devtools.benchlab.exposed_walls import integrate
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import native_result
from devtools.benchlab.simple_cubic_lattice import CASE, INPUT, D, model_at
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from topomt._ackredit import attributed
from topomt.dfnd.api import _topography_from_dfnd_result

B = D / 2
H = F(3, 16)
LANES = {a + b: (y, z) for (a, y), (b, z) in product([('-', -B), ('+', B)], repeat=2)}
PROTOCOL = '3b671581b1981bf86703dc38e9329cefd55930c6eaf2bf40e798637fa999e4b7'


def boxes(split: F | None = None) -> dict[str, Box]:
    """Separate common approaches from four lanes, optionally splitting each."""
    if split is not None and not -H < split < H:
        raise ValueError('Expected a cut inside the central band')
    result = {
        'left': Box(point([-D, -D, -D]), point([-H, D, D])),
        'right': Box(point([H, -D, -D]), point([D, D, D])),
    }
    cuts = [(-H, H)] if split is None else [(-H, split), (split, H)]
    for lane, (y, z) in LANES.items():
        for j, (lo, hi) in enumerate(cuts):
            name = lane if split is None else f'{lane}/{j}'
            result[name] = Box(point([lo, y - B, z - B]), point([hi, y + B, z + B]))
    return result


def slab(model: Model, half_width: F) -> dict:
    """Locate the four central paths within an independently checked slab."""
    if not 0 < half_width < B:
        raise ValueError('Expected a positive half-width below half the grid spacing')
    domain = Box(point([-half_width, -D, -D]), point([half_width, D, D]))
    clipped = replace(model, domain=domain)
    checked = CheckedTopology(clipped, topology_certificate(clipped))
    anchors = {k: point([0, y, z]) for k, (y, z) in LANES.items()}
    locations = checked.query_anchors(anchors=anchors, pairs=[])['locations']
    owners = {k: v['region_id'] for k, v in locations.items()}
    count = checked.result['n_components']
    if None in owners.values() or len(set(owners.values())) != count:
        raise ArithmeticError('Center lines fail to represent the entire slab')
    return dict(half_width_nm=str(half_width), components=count, owner_by_lane=owners)


def _path(y, z):
    first = [(-D, B, B), (-B, B, B)]
    if y != B:
        first.append((-B, y, B))
    if z != B:
        first.append((-B, y, z))
    return first + [(-x, a, b) for x, a, b in reversed(first)]


def _visits(model, path, bins):
    """Keep the original exact scalar endpoints on the dyadic lattice."""
    for a, b in zip(path, path[1:]):
        if sum(x != y for x, y in zip(a, b, strict=True)) != 1:
            raise ValueError('A nonzero axis-aligned step is required')
    rows = []
    for visit in visits(model, path, bins):
        start, end = visit['start_nm'], visit['end_nm']
        if start[0] != start[1] or end[0] != end[1]:
            raise ArithmeticError('Expected exact lattice endpoints')
        rows.append(dict(bin=visit['bin'], arc_nm=[start[0], end[0]]))
    return rows


def _cuts(visited):
    # With this fixed lattice and endpoint pair only the union covers
    # x=0. Absence of a sampled bypass is insufficient in every other case.
    cuts = []
    for n in range(len(LANES) + 1):
        for closed in combinations(sorted(LANES), n):
            free = sorted(k for k, used in visited.items() if used.isdisjoint(closed))
            separates = True if n == len(LANES) else False if free else None
            if separates and free:
                raise ArithmeticError('A route missed the complete separator')
            cuts.append(dict(closed=list(closed), bypasses=free, separates=separates))
    return cuts


def _routes(model, topo):
    data = getattr(topo, 'dfnd')
    (parent,) = [p for p in topo.values() if p.feature_type != 'mouth']
    profile = topo.get_feature_depth_profile(parent.feature_id)
    paths = {}
    bins = boxes()
    for k, (y, z) in LANES.items():
        path = _path(y, z)
        route = trace(model, data, path)
        route['visits'] = _visits(model, path, bins)
        paths[k] = route
    openings = paths['++']['openings']
    if len(set(openings)) != 2 or not set(openings) <= profile['openings'].keys():
        raise ArithmeticError('Missing original endpoint openings')
    for route in paths.values():
        if (
            route['component'] != profile['component_id']
            or route['openings'] != openings
        ):
            raise ArithmeticError('Different finite support or endpoint openings')
    cuts = _cuts(
        {name: {v['bin'] for v in path['visits']} for name, path in paths.items()}
    )
    return dict(
        model=model.digest,
        key=profile['result_key'],
        component_id=profile['component_id'],
        component_key=profile['component_key'],
        parent=parent.feature_id,
        family=parent.feature_type,
        openings=openings,
        lanes=paths,
        cuts=cuts,
    )


@attributed('dfnd', route='benchlab')
def profile() -> dict:
    """Test supplied routes and conserve measures across two subdivisions.

    Returns
    -------
    dict
        Query identity, trace evidence, cut outcomes, original and refined
        free volumes in nm³ and exposed wall and hull areas in nm².

    Raises
    ------
    ValueError
        A source or declared support is inconsistent.
    ArithmeticError
        A ground-truth check or interval comparison fails.
    """
    if sha256((CASE / 'lanes_protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed lane protocol')
    model = model_at(3)
    network, result = native_result(model, backend='python')
    topo = _topography_from_dfnd_result(None, network, result)
    data = getattr(topo, 'dfnd')
    record = _routes(model, topo)
    whole = integrate(model)[0]
    whole['volume'] = whole['raw'][0]
    base = partition(model, data, boxes())
    _check_sum(whole, base.values())
    refined = {}
    for x in (F(0), F(1, 16)):
        rows = partition(model, data, boxes(x))
        _check_sum(whole, rows.values())
        for k, lane in base.items():
            parts = [rows[k]] if k in rows else [rows[f'{k}/0'], rows[f'{k}/1']]
            _check_sum(lane, parts)
        refined[str(x)] = _record(rows)
    return dict(
        **record,
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        probe_nm=str(model.probe),
        backend='python',
        slabs=[slab(model, F(i, 32)) for i in (5, 6, 7)],
        bins=_record(base),
        refinements=refined,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    path = parser.parse_args().output
    if path.exists():
        parser.error('Choose a fresh output path')
    _write(path, profile())
