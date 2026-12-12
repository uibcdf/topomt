"""Integrate strict wet nodes in a fixed box, including split tetrahedra."""

from fractions import Fraction

from devtools.benchlab.junction_profiles import _carrier_volumes, _clipped_power_cells
from devtools.benchlab.probe_access_volumes import (
    _assigned_triangles,
    _clip,
    _domain,
    _faces_and_volume,
    _sum,
)
from devtools.reference_validator.model import Box, Model
from devtools.reference_validator.verify._interval import _exact, _Interval
from devtools.reference_validator.verify.edge_volume import triangle_flux
from devtools.reference_validator.verify.geometry import _squared
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import ProbeAtlas


def agree(a: _Interval, b: _Interval) -> bool:
    """Check overlap of outward bounds without rounding the endpoints."""
    return max(a.lower, b.lower) <= min(a.upper, b.upper)


def _split(model, atlas, ids, witnesses, section):
    support = atlas.support(ids)
    owners = {
        support.locate(tuple(Fraction(x) * atlas.scale for x in p)): i
        for i, p in witnesses.items()
    }
    if len(owners) != len(witnesses) or set(owners) != set(support.pieces):
        raise ValueError('Each local wet region needs a distinct free witness')
    totals = {i: _exact(0) for i in witnesses}
    domain = _clip(_domain(model, atlas.scale, section), atlas.planes(ids).values())
    _, geometric = _faces_and_volume(domain, atlas.scale)
    if not geometric:
        return totals
    covered = Fraction()
    for i, raw in _clipped_power_cells(atlas, domain):
        faces, volume = _faces_and_volume(raw, atlas.scale)
        covered += volume
        center = model.atoms[i].center
        radius = model.atoms[i].radius + model.probe
        for face in faces:
            labels = {
                p: owners[support.locate(tuple(x * atlas.scale for x in p))]
                for p in face
                if _squared(center, p) > radius**2
            }
            for triangle, key in _assigned_triangles(face, center, labels):
                totals[key] += triangle_flux(center, radius, triangle, 128)
    if covered != geometric:
        raise ArithmeticError('Power volumes do not cover the clipped tetrahedron')
    return {i: v.clip(Fraction(), geometric) for i, v in totals.items()}


@attributed('geometry', route='benchlab', retain=False)
def regional_volumes(
    model: Model, graph: dict, section: Box | None = None
) -> tuple[_Interval, dict[int, _Interval]]:
    """Bound the total and per-node open volume in nm³ on one strict graph.

    Use the matching exact model in graph atom order. A box clips the
    integration domain without changing node identities. Reject unresolved
    split ownership and incomplete coverage, including repeated assignments.
    """
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    offsets = {a.source_id: i for i, a in enumerate(model.atoms)}
    cells = {c['tetrahedron_id']: c for c in graph['cells'] if c['region_ids']}
    carriers = {tid: tuple(c['atom_indices']) for tid, c in cells.items()}
    whole, volumes = _carrier_volumes(model, atlas, carriers, section)
    nodes = {}
    for tid, c in cells.items():
        members = c['region_ids']
        if len(members) == 1:
            nodes[members[0]] = volumes[tid]
            continue
        ids = tuple(sorted(offsets[i] for i in carriers[tid]))
        witnesses = {i: graph['nodes'][i]['witness_nm'] for i in members}
        parts = _split(model, atlas, ids, witnesses, section)
        if not agree(_sum(parts.values()), volumes[tid]):
            raise ArithmeticError('Split contributions do not match their carrier')
        nodes.update(parts)
    total = _sum(nodes.values())
    if (
        len(nodes) != len(graph['nodes'])
        or not agree(whole, total)
        or total.upper - total.lower > Fraction(1, 10**9)
    ):
        raise ArithmeticError('Incomplete regional volume allocation')
    return whole, nodes
