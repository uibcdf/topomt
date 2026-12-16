"""Measure escape and lateral walls against the strict DFN on fixed transects."""

import json
from dataclasses import replace
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from pathlib import Path
from typing import Literal

import topomt as tpm
from devtools.benchlab import catalog_topology
from devtools.benchlab.ball_study import quantity
from devtools.benchlab.local_exit_reference import (
    ARTIFACTS,
    CASES,
    PROTOCOL,
    PROTOCOL_SHA,
    TUBE,
    model_for,
    nm,
    receipt,
    station_positions,
    tube_path,
)
from devtools.benchlab.probe_access_volumes import _check_model, native_data
from devtools.benchlab.tube_shared_faces import _fixture
from devtools.benchlab.wall_rays import along, check_event, first_event
from devtools.reference_validator.model import decode_point, point
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._anchor import locate_anchor


def _receive(case, probe_A, backend, model):
    if case != TUBE:
        topo = catalog_topology.run(case, probe_A, backend=backend)
    else:
        system, fixture, digest = _fixture({'tube': case})
        if digest != model.source_sha256:
            raise ValueError('Tube coordinates do not belong to the saved input')
        topo = tpm.get_topography(
            system,
            method='dfnd',
            selection=fixture['source_atom_indices'],
            probe_radius=puw.quantity(float(model.probe), 'nm'),
            epsilon=quantity(fixture['epsilon'], 'epsilon', 'nm'),
            connectivity_policy='shared_faces',
            min_size=0,
            workers=1,
            backend=backend,
        )
    public_data = topo.dfnd
    if case == TUBE:
        # The molecular reader assigns argon a radius one binary64 step above
        # the frozen validator input. Keep both source-bound geometries.
        public_input = catalog_topology._received_model(
            public_data, model.source_sha256
        )
        public_model = replace(public_input, domain=model.domain)
        if any(
            a.center != b.center or a.source_id != b.source_id
            for a, b in zip(public_model.atoms, model.atoms, strict=True)
        ):
            raise ValueError('The molecular reader changed tube centers or atom IDs')
        _check_model(public_data, public_model)
        data = native_data(model, backend=backend)
    else:
        public_model = model
        _check_model(public_data, model)
        data = public_data
    return topo, data, public_model


def _opening_at(location):
    touched = set(location['patch_ids'])
    owners = [
        o['id']
        for o in location['openings'] or []
        if touched.intersection(o['patch_ids'])
    ]
    if location['hull'] != 'boundary' or len(owners) != 1:
        raise ValueError(
            f'Free hull witness lacks one opening: {location["anchor_nm"]}'
        )
    return owners[0]


def _bands_for(coordinate):
    padding = nm(PROTOCOL['axial_padding'])
    return [
        (nm(a) - padding, nm(b) + padding)
        for a, b in PROTOCOL['axial_bands']
        if a <= coordinate <= b
    ]


def _candidate_carriers(graph, opening_ids, atoms, axis, bands):
    # A patch lies in its entire source triangle. Disjoint projections prove
    # absence. Overlap only identifies a possible exit for further checks.
    candidates = []
    for oid in opening_ids:
        for pid in graph['openings'][oid - 1]['patch_ids']:
            values = [atoms[i][axis] for i in graph['patches'][pid]['atom_indices']]
            if any(max(values) >= a and min(values) <= b for a, b in bands):
                candidates.append(pid)
    return sorted(candidates)


@attributed('dfnd')
def observe_profile(
    case: str, probe_A: float, *, backend: Literal['python', 'rust'] = 'python'
) -> dict:
    """Measure one original profile with the requested exact DFND backend.

    Parameters
    ----------
    case, probe_A
        Frozen case name and probe radius in angstroms.
    backend
        DFND implementation for the strict graph and exact witness location.

    Returns
    -------
    dict
        Source-bound openings, public feature counts and local escape evidence
        including the atom IDs and first-event distance bounds of every ray.

    Raises
    ------
    ValueError
        An input differs or a claimed physical witness lacks its native owner.
    """
    model = model_for(case, probe_A)
    topo, data, public_model = _receive(case, probe_A, backend, model)
    return _observe_received(case, probe_A, backend, model, topo, data, public_model)


def _observe_received(case, probe_A, backend, model, topo, data, public_model):
    """Repeat the fixed transect on the supplied strict result."""
    graph = data.dfn.region_graph
    families = catalog_topology._check_public(topo, topo.dfnd.dfn.region_graph)
    axis = 'xyz'.index(PROTOCOL[case]['axis'])
    atoms = {a.source_id: a.center for a in model.atoms}
    path = tube_path(model) if case == TUBE else []

    @cache
    def locate(position):
        return locate_anchor(data, puw.quantity(list(position), 'nm'), backend=backend)

    through = []
    if case == TUBE:
        witnesses = [path[0], path[-1]]
        through = [_opening_at(locate(p)) for p in witnesses]
        owners = {locate(p)['component_id'] for p in path}
        if len(owners) != 1 or None in owners or len(set(through)) != 2:
            raise ValueError('Tube path lacks one component and two terminal openings')
        public_path = tube_path(public_model)
        public_ends = [
            locate_anchor(topo.dfnd, puw.quantity(list(p), 'nm'), backend=backend)
            for p in (public_path[0], public_path[-1])
        ]
        if (
            len({_opening_at(loc) for loc in public_ends}) != 2
            or public_ends[0]['component_id'] != public_ends[1]['component_id']
        ):
            raise ValueError('The molecular reader does not reproduce through passage')
    else:
        profile = next(
            p for p in receipt(case)['profiles'] if p['probe_angstroms'] == probe_A
        )
        witnesses = [decode_point(p) for p in profile['opening_points_nm']]
        if 'cube_lattice_windows' in profile:
            catalog_topology._check_cube_windows(graph, profile['cube_lattice_windows'])
    matched = {_opening_at(locate(p)): i for i, p in enumerate(witnesses)}
    if len(matched) != len(witnesses) or set(matched) != {
        o['id'] for o in graph['openings']
    }:
        raise ValueError(
            'Independent openings and native opening groups do not correspond one to one'
        )
    openings = [
        dict(
            **o,
            reference_witness=matched[o['id']],
            witness_nm=list(map(str, witnesses[matched[o['id']]])),
            patch_atom_indices=[
                graph['patches'][pid]['atom_indices'] for pid in o['patch_ids']
            ],
        )
        for o in graph['openings']
    ]

    rows = []
    bits = PROTOCOL['distance_bits_nm']
    for coordinate, p in zip(
        PROTOCOL['station_coordinates'], station_positions(case, path), strict=True
    ):
        anchor = locate(p)
        if anchor['access'] != 'open':
            raise ValueError('A declared open station lacks its reachable openings')
        reachable = [o['id'] for o in anchor['openings']]
        bands = _bands_for(coordinate)
        candidates = _candidate_carriers(graph, reachable, atoms, axis, bands)
        exit_id, endpoint = None, None
        if case != TUBE:
            up = point((0, 0, 1))
            event = first_event(
                model, p, up, nm(PROTOCOL['exit_path_range']), bits=bits
            )
            if event['kind'] == 'hull':
                endpoint = along(p, up, F(event['distance_nm'][0]))
                location = locate(endpoint)
                exit_id = _opening_at(location)
                if exit_id not in reachable or not set(
                    location['patch_ids']
                ).intersection(candidates):
                    raise ValueError(
                        'Vertical route misses its native hull patch in the padded band'
                    )
        rays = []
        for u, v in PROTOCOL['transverse_directions_fifths']:
            transverse = (F(u, 5), F(v, 5))
            direction = point((*transverse, 0) if axis == 2 else (0, *transverse))
            event = first_event(
                model, p, direction, nm(PROTOCOL['wall_range']), bits=bits
            )
            check_event(
                model, p, direction, event, bits=bits, limit=nm(PROTOCOL['wall_range'])
            )
            if event['kind'] == 'hull':
                q = along(p, direction, F(event['distance_nm'][0]))
                location = locate(q)
                event['exit_opening_id'] = _opening_at(location)
                if event['exit_opening_id'] not in reachable or not set(
                    location['patch_ids']
                ).intersection(candidates):
                    raise ValueError(
                        'Ray misses its component or its local hull patches'
                    )
                if exit_id is None:
                    exit_id, endpoint = event['exit_opening_id'], q
            rays.append(event)
        status = (
            'proved'
            if exit_id is not None
            else ('unresolved' if candidates else 'ruled_out')
        )
        rows.append(
            dict(
                axial_A=coordinate,
                center_nm=list(map(str, p)),
                component_id=anchor['component_id'],
                region_ids=anchor['region_ids'],
                globally_reachable_openings=reachable,
                padded_bands_nm=[[str(a), str(b)] for a, b in bands],
                candidate_hull_patch_ids=candidates,
                local_exit=status,
                exit_opening_id=exit_id,
                exit_point_nm=list(map(str, endpoint)) if endpoint else None,
                rays=rays,
            )
        )
    return dict(
        model_sha256=model.digest,
        public_model_sha256=public_model.digest,
        survey_atom_radius_nm=str(model.atoms[0].radius),
        public_atom_radius_nm=str(public_model.atoms[0].radius),
        probe_A=probe_A,
        stations=rows,
        openings=openings,
        public_features=dict(families),
        through_opening_ids=through,
    )


def write_observations(
    destination: Path, *, backend: Literal['python', 'rust'] = 'python'
) -> None:
    """Replay six original profiles and write them with the independent reference identity."""
    result = dict(
        schema='topomt.benchlab.local-exits-observations/1',
        protocol_sha256=PROTOCOL_SHA,
        reference_sha256=sha256(
            (ARTIFACTS / 'reference.json').read_bytes()
        ).hexdigest(),
        backend=backend,
        cases={
            case: [
                observe_profile(case, r, backend=backend)
                for r in PROTOCOL[case]['probes_A']
            ]
            for case in CASES
        },
    )
    destination.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
