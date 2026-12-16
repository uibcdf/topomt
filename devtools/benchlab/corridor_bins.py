"""Partition one center-hull passage with disjoint axis-aligned boxes."""

from dataclasses import replace
from fractions import Fraction
from itertools import combinations

from devtools.benchlab.exposed_walls import LIMIT, _area, _plane
from devtools.benchlab.limiting_contacts import _section
from devtools.benchlab.probe_access_volumes import _clip, _faces_and_volume, _sum
from devtools.benchlab.wall_sections import _empty, _piece, _prepare
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Box, Model
from devtools.reference_validator.power_contracts import bounding_box, domain_planes
from devtools.reference_validator.verify.geometry import contains, volume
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
