"""Recover one-site dry relief on a folded reference surface."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from itertools import combinations, pairwise
from pathlib import Path

from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.dry_relief_control import INNER
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_atom_roles import _atlas
from devtools.benchlab.probe_access_volumes import _check_model, _faces_and_volume
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import Box, HullDomain, Model, point
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.polytope import _evaluate
from topomt import pyunitwizard as puw
from topomt.dfnd.core._homogeneous import homogeneous
from topomt.dfnd.core.probe_regions import _cap, cross, sub
from topomt.dfnd.core.section_partition import opposite, solid_clip

_UP = (0, 0, 1)


def _fixture(case):
    bottom = [(x, y, -1) for x in (-1, 1) for y in (-1, 1)]
    rim = [(x, y, 1 - F(abs(x), 4)) for x in (-1, 0, 1) for y in (-1, 1)]
    sample = {
        'unraised': (0, 0, 1),
        'ridge': (0, 0, F(3, 2)),
        'offset': (F(1, 2), 0, F(11, 8)),
    }[case]
    sites = [*bottom, *rim, *INNER, sample]
    return Model.from_spheres(
        sites, [2] * len(sites), F(1, 8), domain=Box((-1, -1, -1), (1, 1, 2))
    )


def _projection_interior(vertices, station):
    rim = _cap({(x, y, F(0)) for x, y, _ in vertices}, _UP)
    return len(rim) >= 3 and all(
        cross(sub(b, a), sub(station, a))[2] > 0 for a, b in pairwise((*rim, rim[0]))
    )


def _relief_reference(model, atom):
    others = tuple(a for a in model.atoms if a.source_id != atom.source_id)
    if not _projection_interior([a.center for a in others], atom.center):
        return None
    domain = replace(model, atoms=others).with_center_hull().domain
    if not isinstance(domain, HullDomain):
        raise ArithmeticError('The reduced center hull lacks its checked planes')
    displaced = [plane for plane in domain.planes if _evaluate(plane, atom.center) > 0]
    if not displaced or any(plane[2] <= 0 for plane in displaced):
        return None
    # At the station, the first top facet hit along the viewing axis sets
    # the reference height. More than one reference facet may bound the cap.
    height = max(_evaluate(p, atom.center) / p[2] for p in displaced)
    return domain, displaced, height


def _outside_support(data, atlas, dry_cells, planes):
    carriers = []
    total = F(0)
    for tid in sorted(dry_cells):
        row = dry_cells[tid]
        local = data.network.tetra_atoms[tid]
        remaining = list(combinations([homogeneous(atlas.xyz[i]) for i in local], 3))
        volume = F(0)
        for plane in planes:
            # Keep disjoint interiors by passing only the inside to the next plane.
            volume += _faces_and_volume(
                solid_clip(remaining, opposite(plane)), atlas.scale
            )[1]
            remaining = solid_clip(remaining, plane)
        if volume > 0:
            total += volume
            carriers.append(
                dict(
                    tetrahedron_id=tid,
                    atom_indices=row['atom_indices'],
                    volume_nm3=str(volume),
                )
            )
    return carriers, total


def _dry_inventory(topo, model):
    full = model.with_center_hull()
    if not isinstance(full.domain, HullDomain):
        raise ArithmeticError('The complete center hull lacks its checked volume')
    data = topo.dfnd
    _check_model(data, full)
    # A single inner sphere covers every vertex, hence the entire hull.
    witness = min(model.atoms, key=lambda a: sum(x * x for x in a.center))
    if any(
        _squared(a.center, witness.center) >= (witness.radius + model.probe) ** 2
        for a in model.atoms
    ):
        raise ArithmeticError('Expected a whole-hull dry reference')
    inventory = data.get_face_contacts()
    if len(data.dfn.components.dry) != 1 or any(
        row['state'] != 'dry' for row in inventory['cells'].values()
    ):
        raise ArithmeticError('The certified dry hull lost a dry carrier')
    return full, inventory


def _observe(topo, model):
    full, inventory = _dry_inventory(topo, model)
    data = topo.dfnd
    hull_faces = [
        row for row in inventory['pieces'].values() if row['kind'] == 'dry_hull'
    ]
    projected_sites = sorted(
        {i for row in hull_faces for i in row['sides'][0]['atom_indices']}
    )
    atlas = _atlas(model)
    by_id = {a.source_id: a for a in model.atoms}
    candidates = []
    for i in projected_sites:
        atom = by_id[i]
        reference = _relief_reference(model, atom)
        if reference is None:
            continue
        domain, displaced, height = reference
        carriers, measured = _outside_support(
            data,
            atlas,
            inventory['cells'],
            [(p[:3], p[3] * atlas.scale) for p in displaced],
        )
        exact = full.domain.geometric_volume - domain.geometric_volume
        if measured <= 0 or exact != measured:
            raise ArithmeticError(
                'Clipped dry extent differs from independent hull volumes'
            )
        exposed = [
            row['polygon_nm']
            for row in hull_faces
            if i in row['sides'][0]['atom_indices']
        ]
        area = F(0)
        for polygon in exposed:
            a, b, c = [point(list(map(F, v))) for v in polygon]
            area += abs(cross(sub(b, a), sub(c, a))[2]) / 2
        candidates.append(
            dict(
                tip_atom_index=i,
                reference_support_planes=[list(p) for p in displaced],
                height_nm=str(height),
                volume_nm3=str(exact),
                projected_footprint_nm2=str(area),
                retained_dry_carriers=carriers,
                exposed_face_count=len(exposed),
            )
        )
    return dict(
        candidates=candidates,
        model_sha256=full.digest,
        mesh_key=inventory['mesh_key'],
        result_key=inventory['result_key'],
    )


def _physical(result):
    return {k: v for k, v in result.items() if k != 'retained_dry_carriers'}


def study_relief() -> dict:
    """Infer folded reference facets and replay their localized dry extents."""
    base = _fixture('unraised')
    unraised = _observe(_capture(base), base)
    if unraised['candidates']:
        raise ArithmeticError('The folded base alone produced a relief candidate')
    observations = {}
    for name, expected in (('ridge', F(2, 3)), ('offset', F(1, 2))):
        model = _fixture(name)
        topo = _capture(model)
        row = _observe(topo, model)
        (candidate,) = row['candidates']
        if (
            F(candidate['volume_nm3']) != expected
            or F(candidate['height_nm']) != F(1, 2)
            or candidate['projected_footprint_nm2'] != '4'
        ):
            raise ArithmeticError(
                'The inferred reference fails the analytic folded cap'
            )
        observations[name] = {
            **candidate,
            **{k: v for k, v in row.items() if k != 'candidates'},
        }
    remapped = replace(model, atoms=model.atoms[::-1])
    reversed_topo = _capture(remapped)
    reverse = _observe(reversed_topo, remapped)
    (moved,) = reverse['candidates']
    if _physical(moved) != _physical(candidate) or list(
        reversed_topo.input_context.atom_indices
    ) != [a.source_id for a in remapped.atoms]:
        raise ArithmeticError('The physical cap changed with source order')
    saved = _restore(reversed_topo)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        if (
            saved.input_context.source_id != reversed_topo.input_context.source_id
            or _observe(saved, remapped) != reverse
        ):
            raise ArithmeticError('Saved readback lost the dry extent')
    return dict(
        schema='topomt.benchlab.folded-dry-relief/1',
        unraised=unraised,
        **observations,
        reversed_offset=reverse,
        source_remap_and_saved_readback=True,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study_relief())
