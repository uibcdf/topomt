"""Measure entry depth and directional spans on the original open depressions."""

import argparse
from contextlib import nullcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from time import perf_counter
from typing import Literal
from unittest.mock import patch

import topomt as tpm
from devtools.benchlab.atomic_junction_reference import LAB
from devtools.benchlab.catalog_reference import uniform_pdb_model
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_exit_study import _opening_at
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.wall_rays import along, check_event, first_event
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd import region_graph
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd.identity import _digest

SHALLOW = 'surface_bowl_shallow_d2'
DEEP = 'surface_bowl_deep_d6'
GROOVE = 'surface_groove'
CASES = {
    SHALLOW: '0e34a3b0957a5a82654de407f4a8c43a2ead97637aa85b07c4c307a7ddf40f1f',
    DEEP: 'fd61fe9b09a89d2ee35021499c0a72eb57d4c7e3336a055a8ad44d7d8005cbf4',
    GROOVE: '3ed2bb83a6b047b262c9f1d022547701e8b39b97657111bafd9bcb0b43530d91',
}
PROTOCOL = '7f36b68213c9df2e8f0a9d45e7f8c8febdf73dde355cc1674848e3272647fdd7'
RADII = (1.4, 2.2)
AXIAL = (0, -3, 3, -6, 6)
STATIONS = (
    *((i, 0) for i in AXIAL),
    *((0, i) for i in AXIAL[1:]),
    *product((-3, 3), repeat=2),
)
DOWN = point((0, 0, -1))
LATERAL = {
    'x': (point((-1, 0, 0)), point((1, 0, 0))),
    'y': (point((0, -1, 0)), point((0, 1, 0))),
}
Backend = Literal['python', 'rust']


def _event(model, origin, direction):
    limit = F(10)
    event = first_event(model, origin, direction, limit)
    if event['kind'] == 'excluded':
        blockers = sorted(
            atom.source_id
            for atom in model.atoms
            if _squared(origin, atom.center) <= (atom.radius + model.probe) ** 2
        )
        if (
            event['distance_nm'] != ['0', '0']
            or not blockers
            or blockers != event['atoms']
        ):
            raise ArithmeticError('Invalid exclusion at the roof')
    else:
        check_event(model, origin, direction, event, bits=64, limit=limit)
    if event['kind'] == 'range':
        raise ArithmeticError('The registered range did not reach the hull or wall')
    return event


def _roof_column(model: Model, x: F, y: F) -> tuple[tuple[F, F, F], dict] | None:
    lower, upper = [], []
    for a, b, c, offset in domain_planes(model):
        remaining = offset - a * x - b * y
        if c > 0:
            upper.append(remaining / c)
        elif c < 0:
            lower.append(remaining / c)
        elif remaining < 0:
            return None
    bottom, top = max(lower), min(upper)
    if bottom >= top:
        return None
    roof = point((x, y, top))
    return roof, _event(model, roof, DOWN)


def _column_record(model, roof, event):
    inside = None
    if event['kind'] != 'excluded':
        lower = F(event['distance_nm'][0])
        inside = along(roof, DOWN, lower / 2)
        if lower <= 0 or not segment_is_free(model, inside, roof):
            raise ArithmeticError('A measured depth requires a positive free segment')
    return dict(
        roof_nm=list(map(str, roof)),
        halfway_nm=list(map(str, inside)) if inside is not None else None,
        first_event=event,
    )


def _reference(model):
    rows = []
    for i, j in STATIONS:
        column = _roof_column(model, F(i, 10), F(j, 10))
        if column is None:
            raise ValueError('A registered line does not cross the source hull')
        rows.append(dict(xy_angstrom=[i, j], **_column_record(model, *column)))
    spans = None
    if rows[0]['halfway_nm'] is not None:
        inside = point(list(map(F, rows[0]['halfway_nm'])))
        spans = {}
        for axis, directions in LATERAL.items():
            ends = [_event(model, inside, direction) for direction in directions]
            bounds = [
                str(sum(map(F, values)))
                for values in zip(*(end['distance_nm'] for end in ends), strict=True)
            ]
            spans[axis] = dict(span_nm=bounds, ends=ends)
    return rows, spans


def _attached_opening(lookup, station):
    roof = lookup.locate(point(list(map(F, station['roof_nm']))))
    halfway = station['halfway_nm']
    if halfway is None:
        if roof['access'] != 'excluded':
            raise ArithmeticError(
                f'DFND disagrees on the excluded roof at {station["roof_nm"]}'
            )
        return None
    interior = lookup.locate(point(list(map(F, halfway))))
    oid = _opening_at(roof)
    if (
        interior['hull'] != 'interior'
        or interior['access'] != 'open'
        or interior['component_id'] != roof['component_id']
        or oid not in {o['id'] for o in interior['openings']}
    ):
        raise ArithmeticError(
            f'DFND disagrees with a free vertical path at {station["roof_nm"]}'
        )
    return oid


def _missed_roof(model, lookup, opening, patches):
    verified = []
    for pid in opening['patch_ids']:
        witness = point(list(map(F, patches[pid]['witness_nm'])))
        column = _roof_column(model, witness[0], witness[1])
        if column is None or column[0] != witness:
            continue
        record = _column_record(model, *column)
        if _attached_opening(lookup, record) != opening['id']:
            raise ArithmeticError(
                'The free patch witness belongs to a different opening'
            )
        verified.append(dict(**record, patch_id=pid))
    return max(
        verified, key=lambda row: F(row['first_event']['distance_nm'][0]), default=None
    )


def _observe(topo, model, stations, backend):
    data = topo.dfnd
    _check_model(data, model)
    graph = data.dfn.region_graph
    families = _check_public(topo, graph)
    atlas = region_graph._probe_atlas(
        data.network, data.dfn.query.probe_radius, backend
    )
    lookup = _AnchorLookup(data, graph, atlas)
    features = {f.component_key: f for f in topo.values() if f.feature_type != 'mouth'}
    components = {row['id']: row['component_key'] for row in graph['components']}
    openings = {row['id']: row for row in graph['openings']}
    patches = {row['id']: row for row in graph['patches'] if row['on_hull']}

    def identities(oid):
        if oid is None:
            return dict(parent=None, opening=None, mouth=None)
        owner = openings[oid]
        feature = features[components[owner['component_id']]]
        mouth_id = next(
            (
                mouth.feature_id
                for mouth in topo.children_of(feature.feature_id)
                if mouth.external_link_key == owner['external_link_key']
            ),
            None,
        )
        return dict(parent=feature.feature_id, opening=oid, mouth=mouth_id)

    rows = [
        dict(**row, **identities(_attached_opening(lookup, row))) for row in stations
    ]
    seen = {row['opening'] for row in rows}
    followup = [
        dict(
            **identities(oid),
            roof_witness=_missed_roof(model, lookup, openings[oid], patches),
        )
        for oid in sorted(openings.keys() - seen)
    ]
    dry = [row.raw_record for row in data.dfn.components.dry]
    return dict(
        stations=rows,
        missed_openings=followup,
        families=dict(families),
        result_key=data.dfn.parameters['result_key'],
        wet_key=_digest(
            'wet',
            {
                key: graph[key]
                for key in ('nodes', 'components', 'openings', 'patches', 'seams')
            },
        ),
        dry_key=_digest('dry', dry),
    )


def study(case: str, backends: tuple[Backend, ...]) -> dict:
    """Trace sampled free depth on both strict captures of each frozen model."""
    protocol = LAB / 'open_depression_depth_protocol.md'
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed depth measurement protocol')
    pdb = LAB.parents[3] / 'topomt/data/synthetic' / f'{case}.pdb'
    cuts = []
    for radius in RADII:
        start = perf_counter()
        model = uniform_pdb_model(
            pdb,
            CASES[case],
            F(puw.get_value(puw.quantity(1.88, 'angstroms'), to_unit='nm')),
            F(puw.get_value(puw.quantity(radius, 'angstroms'), to_unit='nm')),
        ).with_center_hull()
        stations, spans = _reference(model)
        reference_seconds = perf_counter() - start
        observations = []
        timings: dict[str, float] = {}
        for backend in backends:
            start = perf_counter()
            topo = tpm.get_topography(
                str(pdb),
                method='dfnd',
                probe_radius=puw.quantity(radius, 'angstroms'),
                min_size=0,
                connectivity_policy='shared_faces',
                dry_adjacency='positive_area',
                backend=backend,
                workers=1,
            )
            observations.append(_observe(topo, model, stations, backend))
            timings[backend] = perf_counter() - start
        if any(other != observations[0] for other in observations[1:]):
            raise ArithmeticError(
                'Strict backends differ on depth or captured geometry'
            )
        cuts.append(
            dict(
                radius_angstrom=radius,
                model_sha256=model.digest,
                atom_radius_nm=str(model.atoms[0].radius),
                probe_nm=str(model.probe),
                halfway_lateral_spans=spans,
                seconds=dict(reference=reference_seconds, **timings),
                **observations[0],
            )
        )
    return dict(
        schema='topomt.benchlab.open-depression-depth/1',
        protocol_sha256=PROTOCOL,
        input_sha256=CASES[case],
        case=case,
        backends=list(backends),
        cuts=cuts,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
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
        _write(args.output, study(args.case, backends))
