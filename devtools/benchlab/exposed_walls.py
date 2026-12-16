"""Free hull area and exposed expanded-sphere area in the same power cells."""

from fractions import Fraction as F

from devtools.benchlab.cavity_shape import _component_integrals
from devtools.benchlab.crossing_area import _triangle
from devtools.benchlab.moment_bounds import require_width
from devtools.benchlab.probe_access_volumes import _check_model, _sum
from devtools.reference_validator.model import HullDomain, Model
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import (
    _exact,
    _Interval,
    _outward,
    _sqrt,
)
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import cross, dot, sub
from topomt.dfnd.data import DFNDData

LIMIT = F(1, 10**12)


def _plane(n, offset):
    k = next(x for x in n if x)
    return tuple(F(x, k) for x in (*n, offset))


def _area(value):
    if value.upper < 0 or value.upper - value.lower > LIMIT:
        raise ArithmeticError('Unresolved surface area')
    return _Interval(max(F(), value.lower), value.upper)


def _face_terms(center, radius, triangle, volume, hull_planes):
    """Return hull area and signed wall flux, skipping degenerate triangles."""
    a, b, c = triangle
    n = cross(sub(b, a), sub(c, a))
    if not any(n):
        return None
    area = _triangle(triangle, center, radius**2)
    hull = area if _plane(n, dot(n, a)) in hull_planes else _exact(0)
    # div(x-center) = 3. On the free side of this sphere the outward
    # normal points toward the atom and the spherical flux is -R*A.
    height = _exact(dot(n, sub(a, center))) / _sqrt(dot(n, n), 256)
    delta = (height * area - _exact(3) * volume) / _exact(radius)
    return hull, _outward(delta, 192)


@attributed('geometry', route='benchlab', retain=False)
def integrate(model: Model, data: DFNDData | None = None) -> dict[int, dict]:
    """Integrate volume moments, free hull and curved wall on a fixed hull.

    Parameters
    ----------
    model
        Exact coordinates, atomic radii and probe in nm.
    data
        Strict DFN for separate component records. Without a DFN, record
        the union of all free space under key zero.

    Returns
    -------
    dict
        Raw moments, free hull area and expanded wall area by source atom.
        Areas use nm squared. Missing atom rows contribute zero.

    Raises
    ------
    ValueError
        Geometry, ownership or source identity is unsupported.
    ArithmeticError
        A requested bound cannot be resolved.
    """
    if not isinstance(model.domain, HullDomain):
        raise ValueError('Expected an atomic-center hull')
    if len({a.center for a in model.atoms}) != len(model.atoms):
        raise ValueError('Wall ownership requires distinct centers')
    if any(a.radius + model.probe <= 0 for a in model.atoms):
        raise ValueError('Expected positive expanded radii')
    ids = [0]
    if data is not None:
        _check_model(data, model)
        graph = data.dfn.region_graph
        if not graph or not graph['components']:
            raise ValueError('Expected a populated strict graph')
        ids = [c['id'] for c in graph['components']]
    hull_planes = {_plane(p[:3], p[3]) for p in domain_planes(model)}
    hull = {cid: _exact(0) for cid in ids}
    walls: dict[int, dict[int, _Interval]] = {cid: {} for cid in ids}

    def collect(atom, cid, triangle, volume):
        terms = _face_terms(
            atom.center, atom.radius + model.probe, triangle, volume, hull_planes
        )
        if terms is None:
            return
        aperture, delta = terms
        hull[cid] += aperture
        i = atom.source_id
        walls[cid][i] = walls[cid].get(i, _exact(0)) + delta

    raw = _component_integrals(model, data, ids, on_face=collect)
    rows = {}
    for cid, moments in raw.items():
        require_width(moments, LIMIT)
        parts = {i: _area(v) for i, v in walls[cid].items()}
        rows[cid] = dict(
            raw=moments,
            hull=_area(hull[cid]),
            walls=parts,
            wall=_area(_sum(parts.values())),
        )
    return rows
