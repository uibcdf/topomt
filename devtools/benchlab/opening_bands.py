"""Partition the true area of each free hull opening into spatial bands."""

from collections import defaultdict
from fractions import Fraction as F

from devtools.benchlab.crossing_area import _partition, _triangle
from devtools.benchlab.exposed_walls import _area
from devtools.benchlab.junction_reference import _clip
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.regional_volumes import agree
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify._interval import _exact, _Interval
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import ProbeAtlas

WIDTH = F(3, 10)
SHIFTS = (F(), WIDTH / 2)


def slices(parts: list[tuple], axis: int, shift: F) -> dict[int, _Interval]:
    """Integrate the free part of planar pieces in 0.3 nm strips.

    Parameters
    ----------
    parts
        Triples of triangle, atom center and expanded squared radius in nm units.
    axis, shift
        Cartesian coordinate and displacement of strip centers in nm.

    Returns
    -------
    dict
        Signed strip index to area bounds in nm². Omitted strips have zero area.

    Raises
    ------
    ValueError
        An invalid coordinate or shift was supplied.
    ArithmeticError
        The area bounds fail the surface budget. The error includes the
        strip and the clipped triangle contributing the widest interval.
    """
    if axis not in range(3) or shift not in SHIFTS:
        raise ValueError('Unregistered band axis or shift')
    normal = tuple(int(k == axis) for k in range(3))
    opposite = tuple(-x for x in normal)
    out: dict[int, _Interval] = {}
    widest: dict[int, tuple] = {}
    for triangle, center, weight in parts:
        # Half-open indexing assigns a face in a cutting plane to the
        # upper band. Shared edges of other triangles have measure zero.
        indices = [(p[axis] + WIDTH / 2 - shift) // WIDTH for p in triangle]
        for i in range(min(indices), max(indices) + 1):
            lo = i * WIDTH + shift - WIDTH / 2
            polygon = _clip(triangle, (*opposite, -lo))
            polygon = _clip(polygon, (*normal, lo + WIDTH))
            for j in range(1, len(polygon) - 1):
                tri = (polygon[0], polygon[j], polygon[j + 1])
                part = _triangle(tri, center, weight)
                out[i] = out.get(i, _exact(0)) + part
                width = part.upper - part.lower
                if i not in widest or width > widest[i][0]:
                    widest[i] = width, tri, center, weight, part
    result = {}
    for i, area in sorted(out.items()):
        if not (area.upper or area.lower):
            continue
        try:
            result[i] = _area(area)
        except ArithmeticError as error:
            _, tri, center, weight, part = widest[i]
            error.add_note(
                f'axis={"xyz"[axis]}, shift={shift} nm, band={i}, area={area} nm², '
                f'widest fragment={part} nm², triangle={tri} nm, '
                f'center={center} nm, squared radius={weight} nm²'
            )
            raise
    return result


def _by_patch(model, graph):
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    coords = {a.source_id: atlas.xyz[i] for i, a in enumerate(model.atoms)}
    groups = defaultdict(list)
    for patch in graph['patches']:
        if patch['on_hull']:
            groups[tuple(patch['atom_indices'])].append(patch)
    result: dict[int, list] = {}
    for ids, patches in groups.items():
        corners = tuple(coords[i] for i in ids)
        support, pieces = _partition(atlas, corners)
        by_point = {
            tuple(F(x) * atlas.scale for x in p['witness_nm']): p['id'] for p in patches
        }
        if len(patches) != len(by_point) or set(support.pieces) != by_point.keys():
            raise ValueError('Mismatch between physical and graph patches')
        for key, triangle, i in pieces:
            vertices = tuple(point([F(x, atlas.scale) for x in p]) for p in triangle)
            atom = model.atoms[i]
            result.setdefault(by_point[key], []).append(
                (vertices, atom.center, (atom.radius + model.probe) ** 2)
            )
    return result


@attributed('geometry', route='benchlab', retain=False)
def opening_areas(model: Model, graph: dict, axes: str) -> dict[int, dict]:
    """Bind uncut and partitioned free areas to each physical opening.

    Parameters
    ----------
    model, graph
        Previously matched hull geometry and strict region graph.
    axes
        Ordered coordinate names of the profile and transverse check.

    Returns
    -------
    dict
        Opening records with total, patch and band areas in nm².

    Raises
    ------
    ValueError, ArithmeticError
        A patch is missing or repeated, or a partition fails area conservation.
    """
    parts = _by_patch(model, graph)
    records = {}
    for opening in graph['openings']:
        pieces = []
        patches = {}
        for pid in opening['patch_ids']:
            if pid not in parts:
                raise ValueError('Missing or repeated hull patch')
            piece = parts.pop(pid)
            patches[pid] = _area(_sum(_triangle(*entry) for entry in piece))
            if patches[pid].lower <= 0:
                raise ArithmeticError('Unresolved free patch')
            pieces.extend(piece)
        total = _area(_sum(patches.values()))
        bands = {}
        for axis in axes:
            for shift in SHIFTS:
                try:
                    areas = slices(pieces, 'xyz'.index(axis), shift)
                except ArithmeticError as error:
                    error.add_note(f'opening={opening["id"]}, model={model.digest}')
                    raise
                if not agree(total, _sum(areas.values())):
                    raise ArithmeticError('Bands do not cover their opening')
                bands[axis + (' shifted' if shift else '')] = areas
        records[opening['id']] = dict(total=total, patches=patches, bands=bands)
    if parts:
        raise ValueError('Unowned opening patch')
    return records
