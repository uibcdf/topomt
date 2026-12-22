"""Replay a fixed scale and terminal policy on exact synthetic slabs."""

import argparse
import gzip
import json
from fractions import Fraction as F
from itertools import pairwise, product
from pathlib import Path
from time import perf_counter
from typing import Literal

from devtools.benchlab import local_exit_reference as local
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_exit_study import _receive
from devtools.benchlab.motif_qualification import _capture
from devtools.benchlab.public_section_exits import LOCAL_REFERENCE, LOCAL_SHA, _snapshot
from devtools.benchlab.route_access_profile import CONNECTED_SHA
from devtools.benchlab.route_escape_study import inputs
from devtools.benchlab.simple_cubic_lattice import CASE, model_at
from devtools.benchlab.wall_rays import along
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from devtools.reference_validator.verify.polytope import _evaluate
from topomt.dfnd.core.probe_regions import height
from topomt.dfnd.core.section_partition import integer_plane
from topomt.dfnd.feature_section_access import _pieces, _SectionAccess, _slab

PROTOCOL = local.ROOT / 'devguide/DFND/route_window_policy_protocol.md'
PROTOCOL_SHA = 'e58e07df7d5a4a1b06e5a4a3e16ee20d87a779bbb39f4fcf37d6059ae5613d2d'
TRANSFER = CASE / 'rectangular_window_transfer_v1.json'
TRANSFER_SHA = '9b4bb56d8a2edf534f5539a2465c4b872a30920da6a6e03b9d0beb52d4e57106'
END_ROLES = ('terminal_a', 'terminal_b')


def _coordinates(points):
    return [list(map(str, p)) for p in points]


def _path(model, points):
    if not all(segment_is_free(model, a, b) for a, b in pairwise(points)):
        raise ArithmeticError('A declared path fails exact all-atom clearance')
    return _coordinates(points)


def _axis_ends(model, axis):
    ends = [
        {
            p
            for p in domain_planes(model)
            if sign * p[axis] > 0 and not any(p[i] for i in range(3) if i != axis)
        }
        for sign in (-1, 1)
    ]
    if any(len(end) != 1 for end in ends):
        raise ValueError('The declared axis does not have two parallel end facets')
    return ends


def _tube_ends(model):
    # The terminal surfaces of this measured tube are oblique. Use only
    # whole supporting facets whose atoms lie in a predeclared end band.
    ends = [set(), set()]
    for plane in domain_planes(model):
        axial = [a.center[2] for a in model.atoms if _evaluate(plane, a.center) == 0]
        if max(axial) < -F(3, 4):
            ends[0].add(plane)
        if min(axial) > F(3, 4):
            ends[1].add(plane)
    if not all(ends):
        raise ValueError('A declared tube end band contains no original hull facets')
    return ends


class _WindowStudy:
    def __init__(self, topo, parent, model, axis, backend, ends=None, route=None):
        self.access = _SectionAccess(topo, parent, backend)
        self.snapshot = _snapshot(topo)
        self.model, self.axis = model, axis
        self.normal = tuple(F(int(i == axis)) for i in range(3))
        self.lower = min(a.center[axis] for a in model.atoms)
        self.upper = max(a.center[axis] for a in model.atoms)
        plane_roles = {p: 'lateral' for p in domain_planes(model)}
        if ends is not None:
            if not ends[0].isdisjoint(ends[1]):
                raise ValueError('Physical terminal facet sets must be disjoint')
            for name, side in zip(END_ROLES, ends, strict=True):
                plane_roles.update(dict.fromkeys(side, name))
        self.native_roles = {
            integer_plane(p[:3], F(p[3]) * self.access.atlas.scale): role
            for p, role in plane_roles.items()
        }
        if self.native_roles.keys() != set(self.access.hull[0]):
            raise ArithmeticError(
                'The native and reference original hull facets differ'
            )

        xyz = {a.source_id: a.center for a in model.atoms}
        self.patch_roles = {}
        for p in self.access.graph['patches']:
            if p['id'] not in self.access.patch_opening:
                continue
            vertices = [xyz[i] for i in p['atom_indices']]
            roles = {
                role
                for plane, role in plane_roles.items()
                if all(_evaluate(plane, v) == 0 for v in vertices)
            }
            if len(roles) != 1:
                raise ArithmeticError('A hull patch triangle lacks a unique facet role')
            self.patch_roles[p['id']] = roles.pop()
        self.terminals = []
        self.route_nm = _path(model, route) if route else None
        if ends is not None:
            for name, endpoint, side in zip(
                END_ROLES, (route[0], route[-1]), ends, strict=True
            ):
                hit = self.witness(self.access.scaled(endpoint))
                if (
                    hit is None
                    or name not in hit['roles']
                    or hit['role'] == 'unresolved'
                ):
                    raise ArithmeticError(
                        'A route endpoint has no verified terminal support'
                    )
                patches = sorted(
                    i for i, role in self.patch_roles.items() if role == name
                )
                self.terminals.append(
                    dict(
                        role=name,
                        planes=[list(p) for p in sorted(side)],
                        patches=patches,
                        opening_ids=sorted(
                            {self.access.patch_opening[i] for i in patches}
                        ),
                        endpoint=hit,
                    )
                )
            passage = topo.get_boundary_passage(
                *(row['patches'] for row in self.terminals), by='patch'
            )
            if self.access.parent['id'] not in passage['component_ids']:
                raise ArithmeticError('The checked route has no finite parent passage')

    def roles_at(self, scaled):
        return {
            role
            for plane, role in self.native_roles.items()
            if height(plane, scaled) == 0
        }

    def witness(self, scaled):
        geometric = self.roles_at(scaled)
        if not geometric:
            return None
        hit = self.access.locate(scaled)
        patches = sorted(self.patch_roles.keys() & set(hit['patch_ids']))
        assigned = {self.patch_roles[i] for i in patches}
        if (
            hit['component_id'] != self.access.parent['id']
            or hit['fit'] != 'free'
            or hit['hull'] != 'boundary'
            or assigned != geometric
        ):
            role = 'unresolved'
        else:
            role = next(iter(geometric)) if len(geometric) == 1 else 'ambiguous'
        return dict(
            point_nm=hit['anchor_nm'],
            role=role,
            roles=sorted(geometric),
            patch_ids=patches,
            opening_ids=sorted({self.access.patch_opening[i] for i in patches}),
        )

    def window(self, station, requested):
        axis = self.axis
        lo, hi = requested
        bounds = (max(lo, self.lower), min(hi, self.upper))
        limits = [along(station, self.normal, p - station[axis]) for p in bounds]
        return dict(
            self.oriented_window(station, self.normal, limits),
            requested_nm=list(map(str, requested)),
            effective_nm=list(map(str, bounds)),
            truncated=bounds != requested,
        )

    def oriented_window(self, station, normal, limits):
        access = self.access
        position = access.scaled(station)
        hit = access.locate(position)
        if (
            hit['hull'] != 'interior'
            or hit['fit'] != 'free'
            or hit['component_id'] != access.parent['id']
        ):
            raise ValueError(
                'The declared window requires a free interior station on the parent'
            )
        _, caps = _slab(normal, station, limits, access.atlas)
        groups, selected, _ = _pieces(
            access.atlas, access.hull[1], position, normal, caps, False
        )
        points = groups[selected]
        kept = {}
        counts = {k: 0 for k in (*END_ROLES, 'lateral', 'ambiguous', 'unresolved')}
        for vertex in points:
            witness = self.witness(vertex)
            if witness is not None:
                role = witness['role']
                counts[role] += 1
                for opening in witness['opening_ids'] or [None]:
                    kept.setdefault((role, opening), witness)
        witnesses = list(kept.values())
        if any(
            not point_is_free(self.model, point(list(map(F, row['point_nm']))))
            for row in witnesses
        ):
            raise ArithmeticError(
                'An original hull witness fails the independent steric test'
            )
        if counts['lateral']:
            status = 'lateral_access'
        elif counts['ambiguous'] or counts['unresolved']:
            status = 'unresolved'
        else:
            status = 'terminal_only' if any(counts.values()) else 'no_hull_access'
        return dict(
            status=status,
            piece_count=len(groups),
            caps_reached=[
                label
                for label, plane in zip(('lower', 'upper'), caps, strict=True)
                if any(height(plane, p) == 0 for p in points)
            ],
            opening_ids=sorted({i for row in witnesses for i in row['opening_ids']}),
            hull_witness_counts=counts,
            witnesses=witnesses,
        )

    def report(self, station, windows):
        if _snapshot(self.access.topo) != self.snapshot:
            raise ArithmeticError('A bounded experiment changed the captured result')
        return dict(
            feature_id=self.access.feature.feature_id,
            model_sha256=self.model.digest,
            probe_nm=str(self.model.probe),
            normal=list(map(int, self.normal)),
            station_nm=list(map(str, station)),
            route_nm=self.route_nm,
            terminal_sides=self.terminals,
            state=self.snapshot,
            windows=windows,
        )

    def at_scales(self, station):
        center = station[self.axis]
        half_widths = {
            'fixed_3_angstrom': F(3, 20),
            'one_probe_diameter': self.model.probe,
            'two_probe_diameters': 2 * self.model.probe,
        }
        return {
            tag: self.window(station, (center - h, center + h))
            for tag, h in half_widths.items()
        }


def _positive(study, row, path):
    lo, hi = map(F, row['effective_nm'])
    if (
        not all(lo <= p[study.axis] <= hi for p in path)
        or study.roles_at(study.access.scaled(path[-1])) != {'lateral'}
        or row['status'] != 'lateral_access'
    ):
        raise ArithmeticError('A slab differs from its checked lateral path')
    row['reference'] = dict(lateral_path_nm=_path(study.model, path))


def _blocked(row, power_upper):
    if power_upper > 0 or row['status'] != 'no_hull_access':
        raise ArithmeticError('A slab differs from its complete covered-boundary proof')
    row['reference'] = dict(cover_power_upper_nm2=str(power_upper))


def _lattice_control(step, backend):
    model = model_at(step)
    topo, _, (parent,), _ = _capture(model, backend)
    q = F(1, 4)
    route = [(x, q, q) for x in (-F(1, 2), F(1, 2))]
    study = _WindowStudy(topo, parent, model, 0, backend, _axis_ends(model, 0), route)
    station = (F(15, 32) if step == 1 else F(0), q, q)
    rows = study.at_scales(station)
    if step == 1:
        for row in rows.values():
            _positive(study, row, (station, (station[0], F(1, 2), q)))
            _path(model, (station, route[1]))
        edge = (F(1, 2), F(1, 2), q)
        _path(model, (route[1], edge))
        mixed = study.witness(study.access.scaled(edge))
        return dict(study.report(station, rows), mixed_edge=mixed)
    rho = model.probe + model.atoms[0].radius
    for tag in ('fixed_3_angstrom', 'one_probe_diameter'):
        h = F(rows[tag]['effective_nm'][1])
        _blocked(rows[tag], h**2 + q**2 - rho**2)
    x = F(7, 32)
    _positive(study, rows['two_probe_diameters'], (station, (x, q, q), (x, F(1, 2), q)))
    tip_station = (F(15, 32), q, q)
    tip = study.window(tip_station, (F(3, 8), F(1, 2)))
    # This entire lateral band is covered by the atoms in the east plane.
    side_power_upper = F(1, 8) ** 2 + q**2 - rho**2
    if side_power_upper > 0 or tip['status'] != 'terminal_only':
        raise ArithmeticError('The near-end window differs from its lateral cover')
    tip['reference'] = dict(
        terminal_path_nm=_path(model, (tip_station, route[1])),
        side_cover_power_upper_nm2=str(side_power_upper),
    )
    return dict(study.report(station, rows), terminal_only_control=tip)


def _transfer_inputs():
    fixture = json.loads(local._checked_bytes(TRANSFER, TRANSFER_SHA))
    steps = tuple(map(F, fixture['grid_steps']))
    indices = fixture['indices_each_axis']
    centers = [
        point([steps[i] * v for i, v in enumerate(k)])
        for k in product(indices, repeat=3)
    ]
    radius, probe = F(fixture['atom_radius']), F(fixture['probe_radius'])
    model = Model.from_spheres(
        centers,
        [radius] * len(centers),
        probe,
        domain=Box(point([-v for v in steps]), point(steps)),
    ).with_center_hull()
    route = [point(list(map(F, fixture[k]))) for k in ('route_start', 'route_end')]
    return fixture, model, route


def _transfer(backend):
    fixture, model, route = _transfer_inputs()
    radius, probe = model.atoms[0].radius, model.probe
    topo, _, (parent,), _ = _capture(model, backend)
    study = _WindowStudy(topo, parent, model, 0, backend, _axis_ends(model, 0), route)
    station = point(list(map(F, fixture['station'])))
    rows = study.at_scales(station)
    if {name: row['status'] for name, row in rows.items()} != fixture[
        'expected_by_window'
    ]:
        raise ArithmeticError(
            'The held-out rectangle differs from its frozen analytic reference'
        )
    path = [point(list(map(F, p))) for p in fixture['lateral_path_nm']]
    for tag in ('fixed_3_angstrom', 'two_probe_diameters'):
        _positive(study, rows[tag], path)
    h = F(rows['one_probe_diameter']['effective_nm'][1])
    _blocked(rows['one_probe_diameter'], h**2 + F(1, 4) ** 2 - (probe + radius) ** 2)
    return study.report(station, rows)


def _crossing(backend, archive):
    model, tips, _ = inputs('four_arm_crossing')
    topo, _, (parent,), _ = _capture(model, backend)
    route = [tips['west'], tips['east']]
    study = _WindowStudy(topo, parent, model, 0, backend, _axis_ends(model, 0), route)
    station = (F('.04'), F(0), F(0))
    rows = study.at_scales(station)
    for tag, lower in (('archive_narrow', F('.039')), ('archive_wide', F('.030'))):
        row = study.window(station, (lower, F('.05')))
        original = archive['cases'][f'slab_{lower}']
        piece = original['pieces'][str(original['selected_piece_id'])]
        if row['opening_ids'] != sorted(map(int, piece['openings'])):
            raise ArithmeticError('A crossing slab differs from its frozen partition')
        row['reference'] = dict(
            connected_archive_sha256=CONNECTED_SHA, lower_nm=str(lower)
        )
        rows[tag] = row
    path = (
        station,
        (F('.032'), F(0), F(0)),
        (F('.032'), F(0), F('.02')),
        (F('.032'), tips['north'][1], F('.02')),
    )
    for tag in ('fixed_3_angstrom', 'one_probe_diameter', 'two_probe_diameters'):
        _positive(study, rows[tag], path)
    return study.report(station, rows)


def _passage(name, backend, reference):
    original = local.model_for(name, 1.4)
    topo, _, model = _receive(name, 1.4, backend, original)
    (parent,) = [p for p in topo.values() if p.feature_type != 'mouth']
    tube = name == local.TUBE
    route = local.tube_path(model) if tube else None
    station = local.station_positions(name, route or [])[3]
    axis = 2 if tube else 0
    study = _WindowStudy(
        topo, parent, model, axis, backend, _tube_ends(model) if tube else None, route
    )
    rows = study.at_scales(station)
    if tube:
        previous = next(r for r in reference['cases'][name] if r['probe_A'] == 1.4)
        lo, hi = map(F, previous['wall_cover']['z_nm'])
        if (
            previous['model_sha256'] != original.digest
            or model.probe < original.probe
            or any(
                a.source_id != b.source_id
                or a.center != b.center
                or a.radius < b.radius
                for a, b in zip(model.atoms, original.atoms, strict=True)
            )
        ):
            raise ArithmeticError(
                'The received tube does not inherit the covered-band reference'
            )
        for row in rows.values():
            a, b = map(F, row['effective_nm'])
            if not lo <= a < b <= hi or row['status'] != 'no_hull_access':
                raise ArithmeticError(
                    'The tube window differs from the continuous covered band'
                )
            row['reference'] = dict(
                covered_z_nm=[str(lo), str(hi)], reference_sha256=LOCAL_SHA
            )
    else:
        target = local.vertical_exit(model, station)
        if target is None:
            raise ArithmeticError('The groove lost its independent vertical witness')
        for row in rows.values():
            _positive(study, row, (station, target))
    return study.report(station, rows)


def replay(backend: Literal['python', 'rust']) -> dict:
    """Check the declared scales with independent geometry and original hull roles."""
    local._checked_bytes(PROTOCOL, PROTOCOL_SHA)
    archive = json.loads(
        gzip.decompress(
            local._checked_bytes(
                local.ARTIFACTS / 'connected_section_access_v1.json.gz', CONNECTED_SHA
            )
        )
    )
    reference = json.loads(local._checked_bytes(LOCAL_REFERENCE, LOCAL_SHA))
    cases = {}
    for name, run in (
        ('four_arm_crossing', lambda: _crossing(backend, archive['crossing'])),
        ('cubic_lattice_tangent', lambda: _lattice_control(3, backend)),
        ('cubic_lattice_shared_opening', lambda: _lattice_control(1, backend)),
        (local.TUBE, lambda: _passage(local.TUBE, backend, reference)),
        (local.GROOVE, lambda: _passage(local.GROOVE, backend, reference)),
        ('rectangular_lattice_transfer', lambda: _transfer(backend)),
    ):
        start = perf_counter()
        cases[name] = run()
        print(name, f'{perf_counter() - start:.3f}s', flush=True)
    return dict(
        schema='topomt.benchlab.route-window-policy/1',
        protocol_sha256=PROTOCOL_SHA,
        transfer_sha256=TRANSFER_SHA,
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a fresh output path')
    _write(args.output, replay(args.backend))
