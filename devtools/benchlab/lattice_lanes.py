"""Check alternative routes between two fixed windows of a simple cubic lattice."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

from devtools.benchlab.corridor_bins import partition
from devtools.benchlab.corridor_path import _pair, _points, trace
from devtools.benchlab.exposed_walls import integrate
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_exit_reference import _clip_segment
from devtools.benchlab.probe_access_volumes import _sum, native_result
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.simple_cubic_lattice import CASE, INPUT, D, model_at
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _exact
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
    """Intersect rectilinear segments with the spatial bins in arc order."""

    def distance(a, b):
        return sum(abs(x - y) for x, y in zip(a, b, strict=True))

    visits: list[dict] = []
    arc = F()
    for a, b in zip(path, path[1:]):
        if sum(x != y for x, y in zip(a, b, strict=True)) != 1:
            raise ValueError('A nonzero axis-aligned step is required')
        pieces = []
        for name, box in bins.items():
            clipped = _clip_segment(a, b, domain_planes(replace(model, domain=box)))
            if clipped is not None:
                lo, hi = (distance(a, v) for v in clipped)
                if lo == hi:
                    raise ValueError(
                        'Isolated contact with a bin needs separate treatment'
                    )
                pieces.append((lo, hi, name))
        cursor = F()
        for lo, hi, name in sorted(pieces):
            if lo != cursor:
                raise ArithmeticError('Incomplete or ambiguous path allocation')
            if visits and visits[-1]['bin'] == name:
                visits[-1]['arc_nm'][1] = str(arc + hi)
            else:
                visits.append(dict(bin=name, arc_nm=[str(arc + lo), str(arc + hi)]))
            cursor = hi
        if cursor != distance(a, b):
            raise ArithmeticError('Incomplete path length')
        arc += cursor
    return visits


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


def _check_sum(expected, rows):
    for key in ('volume', 'wall', 'hull'):
        total = _sum(row[key] for row in rows)
        _pair(total)
        if not agree(expected[key], total):
            raise ArithmeticError(f'Failure to recover {key} across bins')
    for site in set(expected['walls']).union(*(row['walls'] for row in rows)):
        total = _sum(row['walls'].get(site, _exact(0)) for row in rows)
        _pair(total)
        if not agree(expected['walls'].get(site, _exact(0)), total):
            raise ArithmeticError(f'Wall allocation changed for source atom {site}')


def _record(rows):
    return {
        name: dict(
            volume=_pair(r['volume']),
            hull=_pair(r['hull']),
            wall=_pair(r['wall']),
            walls={str(i): _pair(a) for i, a in r['walls'].items()},
            chords_nm={str(i): _points(c) for i, c in r['patches'].items()},
        )
        for name, r in rows.items()
    }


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
