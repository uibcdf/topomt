"""Compare fit, detour and opening area in a fixed trench with and without a roof."""

import argparse
from contextlib import nullcontext
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path
from time import perf_counter
from typing import Literal
from unittest.mock import patch

import topomt as tpm
from devtools.benchlab.catalog_reference import uniform_pdb_model
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.crossing_area import _partition, _triangle
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_exit_reference import ROOT, model_for, nm
from devtools.benchlab.local_exit_study import _opening_at
from devtools.benchlab.opening_bands import SHIFTS, opening_areas, slices
from devtools.benchlab.opening_shape import _save
from devtools.benchlab.probe_access_volumes import _check_model, _sum
from devtools.benchlab.probe_radius_tree import probe_radius_tree
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.rust_clipping import _load_extension
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import contains, volume
from topomt import pyunitwizard as puw
from topomt.dfnd import region_graph
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd.core.probe_regions import ProbeAtlas
from topomt.dfnd.identity import _digest

CASE = ROOT / 'docs/content/benchlab/synthetic/partly_covered_groove'
INPUTS = {
    'open': ROOT / 'topomt/data/synthetic/surface_groove.pdb',
    'covered': CASE / 'input.pdb',
}
INPUT_SHA = '82221cba5009b7a6f1fbb84b9df6b8137f241e0cdb2035d7034ba5169a36f9e5'
PROTOCOL = 'ce76c41cccc4c2f3b1faaf616127709b1f4b4e1fb91d31348f0776e3ae33c1dd'
PROBES = (F(0.12), F(0.14))
LEFT, RIGHT, OUT_X = nm(-10.5), nm(-3.5), F(0.4)
LOW_Y, HIGH_Y = nm(-0.55), nm(-0.45)
LOW_Z, HIGH_Z = nm(2.98), nm(3.02)
Backend = Literal['python', 'rust']


def fixture() -> tuple[Model, Model]:
    """Receive the original and roofed inputs with one independently checked box."""
    if sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed matched-roof protocol')
    source = model_for('surface_groove', 1.4)
    axes = tuple(zip(*(a.center for a in source.atoms), strict=True))
    domain = Box(
        point([min(axis) for axis in axes]), point([max(axis) for axis in axes])
    )
    original = replace(source, probe=PROBES[0], domain=domain)
    roofed = uniform_pdb_model(
        INPUTS['covered'], INPUT_SHA, source.atoms[0].radius, PROBES[0]
    )
    top = domain.upper[2]
    expected = tuple(
        point((F(x / 10), F(y / 10), top))
        for x, y in product((-11, -8, -5), (-5, -2, 1, 4))
    )
    if (
        roofed.atoms[: len(original.atoms)] != original.atoms
        or tuple(a.center for a in roofed.atoms[len(original.atoms) :]) != expected
        or roofed.domain != domain
        or domain_planes(source) != domain_planes(original)
    ):
        raise ValueError('The addition changed the original atoms or the hull')
    return original, roofed


def _grids(model):
    return [sorted({a.center[i] for a in model.atoms}) for i in range(3)]


def _face_margin(model, grids, axis, level, bounds):
    tangents = [i for i in range(3) if i != axis]
    occupied = {
        tuple(a.center[i] for i in tangents)
        for a in model.atoms
        if a.center[axis] == level
    }
    if not set(product(*grids)) <= occupied:
        raise ValueError('A claimed covered lattice sheet has a missing site')
    reach2 = 0
    for positions, (lo, hi) in zip(grids, bounds, strict=True):
        if not lo <= positions[0] <= positions[-1] <= hi:
            raise ValueError('Invalid lattice sheet bounds')
        reach2 += (
            max(
                positions[0] - lo,
                hi - positions[-1],
                *((b - a) / 2 for a, b in pairwise(positions)),
            )
            ** 2
        )
    (radius,) = {a.radius for a in model.atoms}
    return (radius + model.probe) ** 2 - reach2


def _squared_distance(model, lower, upper):
    return min(
        sum(
            max(lo - x, F(0), x - hi) ** 2
            for x, lo, hi in zip(atom.center, lower, upper, strict=True)
        )
        for atom in model.atoms
    )


def _box_margin(model, box):
    if not all(contains(model.domain, p) for p in box.vertices):
        raise ValueError('The transport box leaves the atomic-center hull')
    (radius,) = {a.radius for a in model.atoms}
    return _squared_distance(model, box.lower, box.upper) - (radius + model.probe) ** 2


def _stations(model):
    x = F(-0.8)
    y = (F(-0.2) + F(0.1)) / 2
    top = model.domain.upper[2]
    low = top / 2
    return {
        'covered_station': point((x, y, low)),
        'exposed_station': point((OUT_X, y, low)),
        'exit': point((OUT_X, y, top)),
    }


def strip_reference(original: Model, covered: Model) -> dict:
    """Certify both views of the full strip and the limiting radius at one station."""
    x, y, z = _grids(original)
    (x0, x1), (y0, y1), (z0, z1) = [(a[0], a[-1]) for a in (x, y, z)]
    walls = (
        _face_margin(original, (y, z), 0, x0, ((y0, y1), (z0, z1))),
        _face_margin(original, (y, z), 0, x1, ((y0, y1), (z0, z1))),
        _face_margin(original, (x, z), 1, y0, ((x0, x1), (z0, z1))),
        _face_margin(original, (x, z), 1, y1, ((x0, x1), (z0, z1))),
        _face_margin(original, (x, y), 2, z0, ((x0, x1), (y0, y1))),
    )
    roof_margin = _face_margin(
        covered, ([v for v in x if v < RIGHT], y), 2, z1, ((x0, RIGHT), (y0, y1))
    )
    prism = Box(point((LEFT, LOW_Y, LOW_Z)), point((RIGHT, HIGH_Y, HIGH_Z)))
    baseline = _box_margin(
        replace(original, probe=PROBES[1]), Box(prism.lower, point((RIGHT, HIGH_Y, z1)))
    )
    large = replace(covered, probe=PROBES[1])
    detour = min(
        _box_margin(large, Box(prism.lower, point((OUT_X + nm(0.1), HIGH_Y, HIGH_Z)))),
        _box_margin(
            large,
            Box(
                point((OUT_X - nm(0.1), LOW_Y, LOW_Z)),
                point((OUT_X + nm(0.1), HIGH_Y, z1)),
            ),
        ),
    )
    a, b, c = _stations(covered).values()
    displacement = RIGHT - a[0]
    if min(*walls, roof_margin, baseline, detour) <= 0 or displacement < nm(4.5):
        raise ArithmeticError('The geometric controls failed on the registered models')
    fit2 = _squared_distance(covered, a, a)
    route2 = min(_squared_distance(covered, a, b), _squared_distance(covered, b, c))
    if fit2 != route2:
        raise ArithmeticError(
            'The registered detour limits fit at the selected station'
        )
    radius = covered.atoms[0].radius
    clearance = _sqrt(fit2, 96)
    return dict(
        left_roof_stop_nm=str(RIGHT),
        axial_exit_displacement_lower_nm=str(nm(4.5)),
        volume_nm3=str(volume(prism)),
        wall_margin_nm2=str(min(walls)),
        roof_margin_nm2=str(roof_margin),
        free_direct_margin_nm2=str(baseline),
        free_detour_margin_nm2=str(detour),
        covered_station_fit_clearance_nm=[
            str(clearance.lower - radius),
            str(clearance.upper - radius),
        ],
        covered_station_detour_clearance_nm=[
            str(clearance.lower - radius),
            str(clearance.upper - radius),
        ],
        probe_interval_nm=list(map(str, PROBES)),
        prism_nm=[list(map(str, p)) for p in (prism.lower, prism.upper)],
    )


def _rectangular_roof(model):
    """Use the complete original roof independently of the Delaunay boundary mesh."""
    lo, hi = model.domain.lower, model.domain.upper
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    corners = (
        (lo[0], lo[1], hi[2]),
        (hi[0], lo[1], hi[2]),
        (hi[0], hi[1], hi[2]),
        (lo[0], hi[1], hi[2]),
    )
    support, triangles = _partition(
        atlas, tuple(tuple(v * atlas.scale for v in p) for p in corners)
    )
    pieces = [
        (
            tuple(point([F(v, atlas.scale) for v in p]) for p in tri),
            model.atoms[i].center,
            (model.atoms[i].radius + model.probe) ** 2,
        )
        for _, tri, i in triangles
    ]
    return dict(
        count=len(support.pieces),
        total=_sum(_triangle(*fragment) for fragment in pieces),
        bands={
            'x' + (' shifted' if shift else ''): slices(pieces, 0, shift)
            for shift in SHIFTS
        },
    )


def _query(path, model, backend):
    topo = tpm.get_topography(
        str(path),
        method='dfnd',
        probe_radius=puw.quantity(float(model.probe), 'nm'),
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
        min_size=0,
        workers=1,
        backend=backend,
    )
    data = topo.dfnd
    _check_model(data, model)
    graph = data.dfn.region_graph
    families = _check_public(topo, graph)
    if families != {'pocket': 1, 'mouth': 1}:
        raise ArithmeticError(
            f'Unexpected public topology at {model.probe} nm: {families}'
        )
    parent = next(f for f in topo.values() if f.feature_type == 'pocket')
    atlas = region_graph._probe_atlas(data.network, float(model.probe), backend)
    lookup = _AnchorLookup(data, graph, atlas)
    locations = {name: lookup.locate(p) for name, p in _stations(model).items()}
    owner = locations['exit']['component_id']
    oid = _opening_at(locations['exit'])
    if any(
        loc['access'] != 'open' or loc['component_id'] != owner
        for loc in locations.values()
    ) or any(
        locations[name]['hull'] != 'interior'
        for name in ('covered_station', 'exposed_station')
    ):
        raise ArithmeticError('The certified detour differs from DFND ownership')
    mouth = topo.get_feature_depth_profile(parent.feature_id)
    if mouth['component_id'] != owner or oid not in mouth['openings']:
        raise ArithmeticError('The verified outlet lacks its original public owner')
    return topo, dict(
        feature=parent.feature_id,
        mouth=mouth['openings'][oid]['mouth_id'],
        locations=locations,
        result_key=data.dfn.parameters['result_key'],
        wet_key=_digest(
            'wet',
            {
                k: graph[k]
                for k in ('nodes', 'components', 'openings', 'patches', 'seams')
            },
        ),
        dry_key=_digest('dry', [row.raw_record for row in data.dfn.components.dry]),
    )


def _opening_measure(model, graph, rectangle):
    (area,) = opening_areas(model, graph, 'x').values()
    if rectangle['count'] != 1 or not agree(area['total'], rectangle['total']):
        raise ArithmeticError(
            'The physical upper opening differs from the rectangular reference'
        )
    for key, bands in area['bands'].items():
        reference = rectangle['bands'][key]
        if bands.keys() != reference.keys() or any(
            not agree(v, reference[i]) for i, v in bands.items()
        ):
            raise ArithmeticError(
                'A longitudinal band differs from the rectangular reference'
            )
    return _save(
        dict(total=area['total'], bands=area['bands'], reference=rectangle['total'])
    )


def _local_capacity(path, probe):
    topo = tpm.get_topography(
        str(path),
        method='dfnd',
        probe_radius=puw.quantity(float(probe), 'nm'),
        connectivity_policy='local_capacity',
        min_size=0,
        workers=1,
        backend='python',
    )
    public = {
        feature.component_key: feature
        for feature in topo.values()
        if feature.feature_type != 'mouth'
    }
    rows = []
    for comp in sorted(topo.dfnd.dfn.components.wet, key=lambda row: -row.size):
        feature = public[comp.component_key]
        rows.append(
            dict(
                parent=feature.feature_id,
                type=feature.feature_type,
                node_count=comp.size,
                **{
                    key: comp.morphometrics[key]
                    for key in ('occlusion', 'buriedness', 'elongation')
                },
            )
        )
    return rows


def study(backends: tuple[Backend, ...]) -> dict:
    """Verify the partial cover, openings and ancestry through both strict backends."""
    original, covered = fixture()
    check = strip_reference(original, covered)
    records = {}
    for case, model in zip(INPUTS, (original, covered), strict=True):
        start = perf_counter()
        cuts = []
        first = None
        for r in PROBES:
            current = replace(model, probe=r)
            roof = _rectangular_roof(current)
            observations = []
            for backend in backends:
                topo, row = _query(INPUTS[case], current, backend)
                row['areas_nm2'] = _opening_measure(
                    current, topo.dfnd.dfn.region_graph, roof
                )
                observations.append(row)
                if first is None:
                    first = topo.dfnd
            if any(row != observations[0] for row in observations[1:]):
                raise ArithmeticError('Strict backends differ on the matched groove')
            cuts.append(
                dict(
                    probe_nm=str(r),
                    model_sha256=current.digest,
                    local_capacity=_local_capacity(INPUTS[case], r),
                    **observations[0],
                )
            )
        (low, high) = cuts
        assert first is not None
        trees = [
            probe_radius_tree(
                first,
                puw.quantity(list(PROBES), 'nm'),
                backend=backend,
            )
            for backend in backends
        ]
        if any(tree['intervals'] != trees[0]['intervals'] for tree in trees[1:]):
            raise ArithmeticError('Strict backends differ on the opening ancestry')
        (interval,) = trees[0]['intervals']
        if (interval['larger_result_key'], interval['smaller_result_key']) != (
            high['result_key'],
            low['result_key'],
        ) or any(
            not interval[k]['complete'] or len(interval[k]['links']) != 1
            for k in ('openings', 'regions')
        ):
            raise ArithmeticError(
                'The original mouth or component lacks a verified ancestor'
            )
        records[case] = dict(
            cuts=cuts, lineage=interval, seconds=perf_counter() - start
        )
    return dict(
        schema='topomt.benchlab.partly-covered-groove/1',
        protocol_sha256=PROTOCOL,
        backends=list(backends),
        geometric_reference=check,
        models=records,
        input_sha256=dict(open=original.source_sha256, covered=covered.source_sha256),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    extension = _load_extension(args.rust_library) if args.rust_library else None
    backends: tuple[Backend, ...] = ('python', 'rust') if extension else ('python',)
    with (
        patch.object(region_graph, '_load_installed_extension', lambda: extension)
        if extension
        else nullcontext()
    ):
        _write(args.output, study(backends))
