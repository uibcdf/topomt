"""Keep each signed moment on its original wet node after clipping."""

from fractions import Fraction as F
from functools import reduce

from devtools.benchlab.junction_profiles import _supports
from devtools.benchlab.moment_bounds import ORDER, ZERO, require_width
from devtools.benchlab.moment_flux import (
    LIMIT,
    add,
    integrate,
    power_pieces,
    translate,
    triangle_moments,
)
from devtools.benchlab.probe_access_volumes import (
    _assigned_triangles,
    _check_model,
    _clip,
    _domain,
)
from devtools.reference_validator.model import Box, Model, Tetrahedron, point
from devtools.reference_validator.verify._interval import _Interval
from devtools.reference_validator.verify.geometry import _squared, contains
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import ProbeAtlas
from topomt.dfnd.data import DFNDData


def common(*rows: tuple) -> tuple[_Interval, ...]:
    """Require simultaneous intersection for each of the ten signed entries."""
    result = []
    for key, values in zip(ORDER, zip(*rows, strict=True), strict=True):
        lo = max(value.lower for value in values)
        hi = min(value.upper for value in values)
        if lo > hi:
            raise ArithmeticError(f'Inconsistent bounds for {key}')
        result.append(_Interval(lo, hi))
    return tuple(result)


def _pieces(model, atlas, ids, graph, members, domain):
    support = atlas.support(ids)
    tet = Tetrahedron(tuple(model.atoms[i].center for i in ids))
    owners = {}
    for node in members:
        witness = point(list(map(F, graph['nodes'][node]['witness_nm'])))
        if not contains(tet, witness):
            raise ValueError('Node witness outside its carrier')
        owners[support.locate(tuple(x * atlas.scale for x in witness))] = node
    if len(owners) != len(members) or set(owners) != set(support.pieces):
        raise ValueError('Need one distinct witness per original wet region')
    result = {i: ZERO for i in members}
    for center, radius, faces in power_pieces(model, atlas, domain):
        local: dict[int, tuple] = {}
        for face in faces:
            labels = {
                p: owners[support.locate_free(tuple(x * atlas.scale for x in p))]
                for p in face
                if _squared(center, p) > radius**2
            }
            for triangle, node in _assigned_triangles(face, center, labels):
                flux = triangle_moments(center, radius, triangle)
                local[node] = add(local.get(node, ZERO), flux)
        for node, row in local.items():
            result[node] = add(result[node], translate(row, center))
    return result


@attributed('geometry', route='benchlab', retain=False)
def measure(
    model: Model, data: DFNDData, section: Box | None = None
) -> tuple[tuple, dict[int, tuple]]:
    """Check whole and regional moments at the same fixed Cartesian origin.

    A clip measures a union within each original wet region. Its parts
    need their own connectivity evidence before any path interpretation.
    """
    _check_model(data, model)
    graph = data.dfn.region_graph
    if graph is None:
        raise ValueError('Expected a strict region graph')
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    offsets = {a.source_id: i for i, a in enumerate(model.atoms)}
    cells = {c['tetrahedron_id']: c for c in graph['cells'] if c['region_ids']}
    carriers = {i: tuple(c['atom_indices']) for i, c in cells.items()}
    supports = _supports(model, atlas, carriers, section)
    raw = _domain(model, atlas.scale, section)
    nodes: dict[int, tuple] = {}
    for tid, cell in cells.items():
        ids = tuple(sorted(offsets[i] for i in carriers[tid]))
        members = cell['region_ids']
        if nodes.keys() & set(members):
            raise ValueError('Repeated node')
        domain = _clip(raw, supports[tid][1])
        rows = _pieces(model, atlas, ids, graph, members, domain)
        for row in rows.values():
            require_width(row, LIMIT)
            if row != ZERO and row[0].lower <= 0:
                raise ArithmeticError('Unresolved wet piece volume')
        nodes.update(rows)
    if set(nodes) != set(range(len(graph['nodes']))):
        raise ValueError('Incomplete regional moment assignment')
    whole = integrate(model, section)
    total = reduce(add, nodes.values(), ZERO)
    require_width(total, LIMIT)
    common(whole, total)
    return whole, nodes
