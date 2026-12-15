"""Measure whole enclosed components and their union on the catalog hull."""

from collections.abc import Callable
from dataclasses import replace
from fractions import Fraction as F
from functools import cache, reduce
from hashlib import sha256

from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab import moment_flux as flux
from devtools.benchlab import shape_study as study
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.junction_profiles import _clipped_power_cells
from devtools.benchlab.probe_access_volumes import (
    _assigned_triangles,
    _check_model,
    _clip,
    _domain,
    _faces_and_volume,
)
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Atom, Model, point
from devtools.reference_validator.power_contracts import bounding_box, domain_planes
from devtools.reference_validator.verify._interval import _Interval
from devtools.reference_validator.verify.geometry import _squared, point_is_free, volume
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import ProbeAtlas
from topomt.dfnd.data import DFNDData

SOURCES = {
    'oblate_void': '0e59a9c66799fc3399d55b235bce8a68b04693102b2a9c287bc440ad12a204d6',
    'void_with_island': '0db5ff958e62d843f7203104fdc10d3d04c620b9c02ae94de3cc3e50b430322c',
}


def _component_integrals(
    model: Model,
    data: DFNDData | None,
    ids: list[int],
    *,
    on_face: Callable[[Atom, int, tuple, _Interval], None] | None = None,
) -> dict[int, tuple]:
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    # Cut to the large hull last, once each power cell has few faces.
    box = _domain(replace(model, domain=bounding_box(model)), atlas.scale, None)
    planes = [(p[:3], p[3] * atlas.scale) for p in domain_planes(model)]
    totals = {cid: flux.ZERO for cid in ids}

    @cache
    def owner(p):
        if len(ids) == 1:
            return ids[0]
        if data is None:
            raise ValueError('Separate components need a strict graph')
        return study.locate(data, p)['component_id']

    covered = F()
    for i, cell in _clipped_power_cells(atlas, box):
        faces, geometric = _faces_and_volume(_clip(cell, planes), atlas.scale)
        covered += geometric
        if not geometric:
            continue
        atom = model.atoms[i]
        center, radius = atom.center, atom.radius + model.probe
        local: dict[int, tuple] = {}
        for face in faces:
            labels = {p: owner(p) for p in face if _squared(p, center) > radius**2}
            for tri, cid in _assigned_triangles(face, center, labels):
                part = flux.triangle_moments(center, radius, tri)
                if on_face is not None:
                    on_face(atom, cid, tri, part[0])
                local[cid] = flux.add(local.get(cid, flux.ZERO), part)
        for cid, row in local.items():
            totals[cid] = flux.add(totals[cid], flux.translate(row, center))
    if covered != volume(model.domain):
        raise ArithmeticError('Power cells failed to cover the exact catalog hull')
    return totals


def profile_at(case: str, radius: float) -> dict:
    """Check the strict graph, public features and each reference representative."""
    if (
        sha256((catalog.STUDIES / case / 'reference_v1.json').read_bytes()).hexdigest()
        != SOURCES[case]
    ):
        raise ValueError('Different reference profile')
    receipt = catalog.read_reference(case)
    (profile,) = [
        row for row in receipt['profiles'] if float(row['probe_angstroms']) == radius
    ]
    limits = (
        HullLimits(max_triangular_facets=244)
        if case == 'void_with_island'
        else HullLimits()
    )
    model = catalog_hull_model(catalog.PDBS[case], receipt, profile, hull_limits=limits)
    topo = catalog.run(case, radius, backend='python')
    counts = catalog.inspect(topo, receipt, profile)
    data: DFNDData = getattr(topo, 'dfnd')
    _check_model(data, model)
    graph = data.dfn.region_graph
    if graph is None or graph['openings']:
        raise ValueError('Expected only closed regions')
    components = {c['id']: c for c in graph['components']}
    references = {}
    for row in profile['regions']:
        p = point([F(int(a), int(b)) for a, b in row['representative_nm']])
        cid = study.locate(data, p)['component_id']
        if not point_is_free(model, p) or cid in references:
            raise ValueError(
                'Reference representatives lost their distinct free regions'
            )
        references[cid] = row['region_id']
    if references.keys() != components.keys():
        raise ValueError('Incomplete reference assignment')
    result = dict(
        key=data.dfn.parameters['result_key'],
        model_sha256=model.digest,
        counts=counts,
        pdb_sha256=receipt['pdb_sha256'],
        components={},
        union=None,
    )
    if limits.max_triangular_facets:
        result['hull_limits'] = limits.to_record()
    if not components:
        return result
    totals = _component_integrals(model, data, list(components))
    for cid, raw in totals.items():
        entry = components[cid]
        result['components'][references[cid]] = dict(
            component=cid,
            witness=study.witness(model, data, entry['region_ids'][0]),
            moments=study.inputs._store(raw),
            **study.observation(model, data, raw, component=cid),
        )
    whole = reduce(flux.add, totals.values(), flux.ZERO)
    result['union'] = dict(
        moments=study.inputs._store(whole), **study.observation(model, data, whole)
    )
    return result


@attributed('dfnd', route='benchlab')
def cavity(case: str, *, probe: float | None = None) -> dict:
    """Measure one or both registered probes, including empty free sets."""
    radii = (1.4, 2.2) if probe is None else (probe,)
    return dict(
        source_sha256=SOURCES[case],
        profiles={str(r): profile_at(case, r) for r in radii},
    )
