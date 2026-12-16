"""Partition one center-hull passage with disjoint axis-aligned boxes."""

from dataclasses import replace
from fractions import Fraction
from itertools import combinations

from devtools.benchlab.corridor_path import _pair, _points
from devtools.benchlab.exposed_walls import LIMIT, _area, _plane
from devtools.benchlab.limiting_contacts import _section
from devtools.benchlab.local_exit_reference import _clip_segment
from devtools.benchlab.probe_access_volumes import _clip, _faces_and_volume, _sum
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.wall_sections import _empty, _interval, _piece, _prepare
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_contracts import bounding_box, domain_planes
from devtools.reference_validator.verify._interval import _exact, _sqrt
from devtools.reference_validator.verify.geometry import _squared, contains, volume
from devtools.reference_validator.verify.polytope import _vertices
from topomt._ackredit import attributed
from topomt.dfnd.data import DFNDData


def _validate(bounds, boxes):
    for box in boxes:
        if not contains(bounds, box.lower) or not contains(bounds, box.upper):
            raise ValueError('Bin outside the hull bounding box')
    for a, b in combinations(boxes, 2):
        if all(a.lower[i] < b.upper[i] and b.lower[i] < a.upper[i] for i in range(3)):
            raise ValueError('Bin interiors overlap')
    if sum(map(volume, boxes)) != volume(bounds):
        raise ValueError('Bins must cover the hull bounding box')


@attributed('geometry', route='benchlab', retain=False)
def partition(model: Model, data: DFNDData, boxes: dict[str, Box]) -> dict[str, dict]:
    """Measure free volume, original hull and curved wall in each spatial bin.

    Parameters
    ----------
    model, data
        Exact center-hull model and matching one-component strict DFND query.
    boxes
        Named boxes tiling the bounding box in nm. Shared planar cuts
        contribute neither volume nor positive curved area.

    Returns
    -------
    dict
        Per-bin interval bounds in nm³ and nm². Each positive wall patch
        retains its source atom and a chord crossing the expanded sphere.

    Raises
    ------
    ValueError
        Overlap, incomplete coverage or unsupported geometry.
    ArithmeticError
        The checked support, coverage or requested precision fails.
    """
    _validate(bounding_box(model), boxes.values())
    scale, raw, cells = _prepare(model, data)
    hull = {_plane(p[:3], p[3]) for p in domain_planes(model)}
    covered = Fraction()
    rows = {}
    for name, box in boxes.items():
        cuts = domain_planes(replace(model, domain=box))
        planes = [(p[:3], p[3] * scale) for p in cuts]
        row = _empty()
        for atom in model.atoms:
            site = atom.source_id
            cell = cells[site]
            clipped = _clip(raw[site], planes)
            faces, size = _faces_and_volume(clipped, scale)
            if not size:
                continue
            covered += size
            if not cell['free_vertices']:
                continue
            support = tuple(sorted(set(cell['support_planes']).union(cuts)))
            vertices = _vertices(support, HullLimits())
            if set(vertices) != {p for face in faces for p in face}:
                raise ArithmeticError('Clipped vertices differ from the checked bin')
            proof = _section(
                vertices, support, atom.center, (atom.radius + model.probe) ** 2
            )
            # Both parts of the original hull belong to this bin, even the
            # high face that the regular band reader assigns to the next bin.
            amount, wall, opening, high = _piece(
                atom, model.probe, faces, hull, 0, box.upper[0]
            )
            row['volume'] += amount.clip(Fraction(), size)
            row['hull'] += opening + high
            if proof['kind'] == 'patch':
                if wall.lower <= 0:
                    raise ArithmeticError('Unresolved positive wall patch')
                row['walls'][site] = wall
                row['patches'][site] = proof['chord_nm']
            elif wall.lower > 0:
                raise ArithmeticError('Wall lacks sphere intersection support')
        row['wall'] = _area(_sum(row['walls'].values()))
        row['hull'] = _area(row['hull'])
        if row['volume'].upper - row['volume'].lower > LIMIT:
            raise ArithmeticError('Unresolved volume in a spatial bin')
        rows[name] = row
    if covered != volume(model.domain):
        raise ArithmeticError('Clipped cells do not recover the complete hull')
    return rows


def visits(model: Model, path: list[tuple], bins: dict[str, Box]) -> list[dict]:
    """Assign a supplied polyline to boxes in traversal order.

    Parameters
    ----------
    model, path, bins
        Model, checked positions in nm and spatial boxes in its coordinate frame.
        Clearance and component membership are checked separately by the caller.

    Returns
    -------
    list of dict
        Ordered visits with start, end and length bounds in nm. Re-entry
        starts a new visit without duplicating the box's spatial measures.

    Raises
    ------
    ValueError
        A step is missing, stationary, outside the hull or touches an
        extra box at an isolated point.
    ArithmeticError
        A positive span has no owner or multiple owners.
    """
    if len(path) < 2:
        raise ValueError('A path needs at least two points')
    positions = [point(p) for p in path]
    if not all(contains(model.domain, p) for p in positions):
        raise ValueError('Path outside the declared hull')
    planes = {k: domain_planes(replace(model, domain=b)) for k, b in bins.items()}
    rows: list[dict] = []
    arc = _exact(0)
    for a, b in zip(positions, positions[1:]):
        if a == b:
            raise ValueError('Expected a nonzero step')
        # Order on the exact segment parameter. Rounding arc lengths
        # before this test could hide a gap or duplicate a boundary.
        i = next(j for j in range(3) if a[j] != b[j])
        spans = []
        for name, cuts in planes.items():
            clipped = _clip_segment(a, b, cuts)
            if clipped is None:
                continue
            lo, hi = ((p[i] - a[i]) / (b[i] - a[i]) for p in clipped)
            if lo == hi:
                raise ValueError('Isolated contact with a bin needs separate treatment')
            spans.append((lo, hi, name))
        length = _sqrt(_squared(a, b), 192)
        cursor = Fraction()
        for lo, hi, name in sorted(spans):
            if lo != cursor:
                raise ArithmeticError('Incomplete or ambiguous path allocation')
            if not rows or rows[-1]['bin'] != name:
                rows.append(dict(bin=name, start_nm=_pair(arc)))
            arc += length * _exact(hi - lo)
            rows[-1]['end_nm'] = _pair(arc)
            cursor = hi
        if cursor != 1:
            raise ArithmeticError('Incomplete path length')
    for row in rows:
        row['length_nm'] = _pair(_interval(row['end_nm']) - _interval(row['start_nm']))
    return rows


def _check_sum(expected, rows):
    rows = tuple(rows)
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
