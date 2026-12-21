"""Locate the first join of two basins on a designated spherical wall chart."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path
from typing import Literal

from devtools.benchlab import surface_pass as base
from devtools.benchlab.aperture import Sections
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.probe_access_volumes import native_result
from devtools.benchlab.shape_study import locate
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._wall_chart import _births as _births
from topomt.dfnd._wall_chart import _predict_wall_passes, _wall_chart
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.data import DFNDData

INPUT = 'c696ad0616a4b2b722c4fa22accab45bb97dbba1b3b7e9f5bd235fa983e29952'
PROTOCOL = '44afd1c7d47682276b28863af25b0c762da9f0716ab0b2dc47fb8b5236c48f5b'
REFERENCE = '09996f3156059ed2b42a707f6182dc8048cff55cd65ad5f29e808686d3a479d2'
CASES = ('symmetric', 'asymmetric')


def fixture(case: str) -> tuple[Model, dict, dict]:
    """Apply the frozen wall-row intervention in the original frame."""
    model, original = base.fixture()
    variant = json.loads(base._read('asymmetric_input_v1.json', INPUT))
    base._read('wall_sweep_protocol.md', PROTOCOL)
    if variant['base_input_sha256'] != model.source_sha256 or case not in CASES:
        raise ValueError('The wall variant needs the original floor and frame')
    assert isinstance(model.domain, Box)
    if case == 'asymmetric':
        unit = F(original['lattice_unit_nm'])
        shift = variant['moved_floor_and_roof_row']
        old, new = unit * F(shift['from_y']), unit * F(shift['to_y'])
        atoms = tuple(
            replace(a, center=point((a.center[0], new, a.center[2])))
            if a.center[1] == old
            else a
            for a in model.atoms
        )
        x, _, z = model.domain.upper
        hull = Box(model.domain.lower, point((x, new, z)))
        if not set(hull.vertices) <= {a.center for a in atoms}:
            raise ArithmeticError('The moved roof and floor must still define the hull')
        model = replace(model, atoms=atoms, domain=hull, source_sha256=INPUT)
    return model, original, variant


def _chart(model: Model, atoms: list[Atom]):
    floor = sorted(
        (a for a in model.atoms if a.center[2] == 0), key=lambda a: a.source_id
    )
    if (
        not isinstance(model.domain, Box)
        or sorted(atoms, key=lambda a: a.source_id) != floor
    ):
        raise ValueError('The chart needs all floor atoms of a rectangular hull')
    upper_wall = max(a.radius + model.probe for a in floor)
    if any(
        a.center[2] - a.radius - model.probe <= upper_wall
        for a in model.atoms
        if a.center[2]
    ):
        raise ValueError('An upper ball intersects the possible floor heights')
    return _wall_chart(
        {atom.source_id: (atom.center, atom.radius) for atom in floor},
        model.probe,
        (model.domain.lower[:2], model.domain.upper[:2]),
    )


@attributed('geometry', route='benchlab', retain=False)
def detect(model: Model, atoms: list[Atom]) -> dict:
    """Find the two lowest births and report the crossings at their first join."""
    return _predict_wall_passes(*_chart(model, atoms))


def oracle(case: str) -> dict:
    """Evaluate the row-spacing formulas independently of the chart graph."""
    _, original, variant = fixture(case)
    unit = F(original['lattice_unit_nm'])
    north = (
        F(1) if case == 'symmetric' else F(variant['moved_floor_and_roof_row']['to_y'])
    )
    y = (north * north - 1) / (2 * north)
    expanded = F(original['floor_radius_lattice_units']) + F(
        original['probe_lattice_units']
    )
    return dict(
        basins_xy_nm=[[str(sign * unit), str(y * unit)] for sign in (-1, 1)],
        basin_height2_nm2=str((expanded**2 - 1 - y * y) * unit**2),
        first_join_height2_nm2=str((expanded**2 - (north / 2) ** 2) * unit**2),
        first_passes_xy_nm=[
            ['0', str(c * unit)]
            for c in ([-F(1, 2), F(1, 2)] if north == 1 else [north / 2])
        ],
        later_pass_height2_nm2=None
        if north == 1
        else str((expanded**2 - F(1, 4)) * unit**2),
        patch_counts=[0, 0 if north == 1 else 1, 2],
    )


def _caps(model, original, variant):
    domain = model.domain
    for cutoff in variant['test_caps_lattice_units']:
        cap = F(cutoff) * F(original['lattice_unit_nm'])
        yield (
            cap,
            replace(model, domain=Box(domain.lower, point((*domain.upper[:2], cap)))),
        )


def reference(case: str) -> dict:
    """Check full and capped 3D connectivity independently of the wall graph."""
    model, original, variant = fixture(case)
    assert isinstance(model.domain, Box)
    result = oracle(case)
    unit = F(original['lattice_unit_nm'])
    anchors = {
        k: base._lifted(F(x) / unit, F(y) / unit, model, unit, original)[0]
        for k, (x, y) in zip(('left', 'right'), result['basins_xy_nm'], strict=True)
    }
    receipts = []
    join = F(result['first_join_height2_nm2'])
    for cap, clipped in [
        *_caps(model, original, variant),
        (model.domain.upper[2], model),
    ]:
        checked = CheckedTopology(clipped, topology_certificate(clipped))
        row = checked.query_anchors(anchors=anchors, pairs=[('left', 'right')])
        connects = row['pairs'][0]['connected']
        if connects != (cap**2 > join):
            raise ArithmeticError(
                'Independent cap membership disagrees with the analytic barrier'
            )
        receipts.append(
            dict(
                cap_nm=str(cap),
                connects=connects,
                components=checked.result['n_components'],
                openings=checked.result['n_boundary_patches'],
                certificate_sha256=row['topology_certificate_sha256'],
            )
        )
    return dict(
        model_sha256=model.digest, protocol_sha256=PROTOCOL, receipts=receipts, **result
    )


def read_reference() -> dict:
    """Receive the cap reference frozen before the independent DFND experiment."""
    return json.loads(
        gzip.decompress(base._read('wall_sweep_reference_v1.json.gz', REFERENCE))
    )


def _bind_pass(model, data, areas, xy, atoms):
    x, y = map(F, xy)
    h2, owners = base._floor_squared(model, x, y)
    if not set(atoms) <= set(owners):
        raise ArithmeticError(
            'A predicted limiting atom does not support the wall at the pass'
        )
    p = point((x, y, base._above_square_root(h2) + F(1, 2048)))
    location = locate(data, p)
    support: dict[int, list[int]] = {i: [] for i in atoms}
    for rid in location['region_ids']:
        for i in support:
            atom = areas['regions'][rid]['atoms'].get(i)
            if atom and puw.get_value(atom['wall']['interval'][0], to_unit='nm**2') > 0:
                support[i].append(rid)
    if not all(support.values()):
        raise ArithmeticError('A predicted pass atom has no native wall support')
    return dict(xy_nm=xy, lift_nm=list(map(str, p)), regions_by_atom=support)


def observe(case: str, ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Predict on native wall supports before consulting the physical cap reference."""
    model, original, variant = fixture(case)
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    data = getattr(topo, 'dfnd', None)
    if not isinstance(data, DFNDData) or data.dfn.region_graph is None:
        raise ArithmeticError('The wall sweep needs a captured strict DFN')
    graph = data.dfn.region_graph
    inventory = [len(graph[k]) for k in ('components', 'openings')]
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    areas = topo.get_feature_wall_areas(parent.feature_id)
    atoms = [
        a for a in model.atoms if a.center[2] == 0 and a.source_id in areas['atoms']
    ]
    predicted = detect(model, atoms)
    if (
        ref['model_sha256'] != model.digest
        or ref['protocol_sha256'] != PROTOCOL
        or inventory != [ref['receipts'][-1][key] for key in ('components', 'openings')]
        or predicted['first_join_height2_nm2'] != ref['first_join_height2_nm2']
        or [row['xy_nm'] for row in predicted['passes']] != ref['first_passes_xy_nm']
        or [row['vertices_xy_nm'] for row in predicted['selected_basins']]
        != [[p] for p in ref['basins_xy_nm']]
        or {row['height2_nm2'] for row in predicted['selected_basins']}
        != {ref['basin_height2_nm2']}
    ):
        raise ArithmeticError(
            'The automatic wall prediction differs from the independent reference'
        )
    sections = []
    for (cap, clipped), count in zip(
        _caps(model, original, variant), ref['patch_counts'], strict=True
    ):
        cut = Sections(clipped).cut(point((0, 0, 0)), point((1, 0, 0)))
        if len(cut.parts) != count:
            raise ArithmeticError(
                'The capped middle section differs from the wall-line oracle'
            )
        sections.append(
            dict(
                cap_nm=str(cap),
                patches=count,
                area_nm2=[[str(p.area.lower), str(p.area.upper)] for p in cut.parts],
            )
        )
    return dict(
        finite_inventory=inventory,
        prediction=predicted,
        sections=sections,
        pass_support=[
            _bind_pass(model, data, areas, row['xy_nm'], row['limiting_atoms'])
            for row in predicted['passes']
        ],
        basin_support=[
            _bind_pass(model, data, areas, p, base._floor_squared(model, *map(F, p))[1])
            for p in ref['basins_xy_nm']
        ],
        model_sha256=model.digest,
        source_attribution=data.attribution,
    )


def public_passes(backend: Literal['python', 'rust']) -> dict:
    """Replay the public wall reader against the independent positive and negative controls."""
    from devtools.benchlab import interior_wall_join

    def evaluate(model, thickness=None):
        network, capture = native_result(model, backend=backend)
        topo = _topography_from_dfnd_result(None, network, capture)
        (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
        before, features = _state(topo, capture), topo.to_records()
        result = topo.get_feature_surface_passes(
            parent.feature_id,
            [a.source_id for a in model.atoms if a.center[2] == 0],
            layer_thickness=puw.quantity(thickness, 'nm')
            if thickness is not None
            else None,
            backend=backend,
        )
        if before != _state(topo, capture) or features != topo.to_records():
            raise ArithmeticError(
                'Surface analysis changed the native capture or features'
            )
        # The wall and path evidence are comparable across backends.
        return {
            k: v
            for k, v in result.items()
            if k not in ('source_attribution', 'scientific_attribution')
        }

    positive = {}
    for name, expected in read_reference().items():
        model, _, _ = fixture(name)
        report = evaluate(model)
        if (
            model.digest != expected['model_sha256']
            or report['status'] != 'connected'
            or report['first_join_height2_nm2'] != expected['first_join_height2_nm2']
            or [p['xy_nm'] for p in report['passes']] != expected['first_passes_xy_nm']
            or [b['vertices_xy_nm'] for b in report['basins']]
            != [[p] for p in expected['basins_xy_nm']]
        ):
            raise ArithmeticError(
                'The public wall pass differs from the capped reference'
            )
        positive[name] = report
    model, _, _ = interior_wall_join.fixture()
    expected = interior_wall_join.read_reference()
    detached = {}
    for layer, status in (
        (F(0), 'separate'),
        (F(1, 20), 'separate'),
        (F(1, 16), 'unresolved'),
    ):
        report = evaluate(model, layer)
        if (
            model.digest != expected['model_sha256']
            or report['status'] != status
            or [b['vertices_xy_nm'] for b in report['basins']]
            != [[p] for p in expected['basins_xy_nm']]
            or report['passes']
            or report['interior']['status'] != 'connected'
        ):
            raise ArithmeticError(
                'The public wall layer or interior route differs from the reference'
            )
        detached[str(layer)] = report
    return dict(
        schema='topomt.benchlab.public-surface-passes/1',
        positive_reference_sha256=REFERENCE,
        detached_reference_sha256=interior_wall_join.REFERENCE,
        continuous_walls=positive,
        detached_walls=detached,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('reference', 'observe', 'public'))
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    if args.stage == 'reference':
        _write(args.output, {name: reference(name) for name in CASES})
    elif args.stage == 'public':
        _write(args.output, public_passes(args.backend))
    else:
        _write(
            args.output,
            {
                name: observe(name, ref, backend=args.backend)
                for name, ref in read_reference().items()
            },
        )
