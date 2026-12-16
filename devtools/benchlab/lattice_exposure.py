"""Measure the paired lattice openings, wall geometry and direct exits."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.crossing_area import _triangle
from devtools.benchlab.exposed_walls import _area, integrate
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.junction_reference import _clip
from devtools.benchlab.local_exit_reference import STUDIES, receipt
from devtools.benchlab.local_exit_study import _opening_at, _receive
from devtools.benchlab.local_moments import _store
from devtools.benchlab.opening_bands import _by_patch, opening_areas
from devtools.benchlab.opening_shape import _save
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.shape_study import observation
from devtools.benchlab.wall_rays import along, hull_distance
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Model, decode_point, decode_scalar
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _exact
from devtools.reference_validator.verify.polytope import _result, _vertices
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.data import DFNDData

REGULAR = 'pathological_perfect_cube'
DISPLACED = 'pathological_jittered_cube'
PROTOCOL = sha256(
    (STUDIES / DISPLACED / 'lattice_protocol.md').read_bytes()
).hexdigest()
ORIGIN = (F('-0.1'),) * 3
SECTORS = {
    '-x': (-1, 0, 0),
    '-y': (0, -1, 0),
    '-z': (0, 0, -1),
    '+x': (1, 0, 0),
    '+y': (0, 1, 0),
    '+z': (0, 0, 1),
    'diagonal': (1, 1, 1),
}


def _direct_volume(model: Model, *, cut: F = F('-0.4')) -> F:
    # Past this cut, a nonnegative displacement preserves the separating
    # coordinate of every atom, even beyond the first hull intersection.
    if cut > min(ORIGIN):
        raise ValueError('Clipped volume must contain the reference point')
    if any(min(a.center) + a.radius + model.probe >= cut for a in model.atoms):
        raise ValueError('Cannot certify escape in the positive octant')
    planes = domain_planes(model)
    if any(sum(p[:3]) * ORIGIN[0] >= p[3] for p in planes):
        raise ValueError('Expected the reference point strictly inside the hull')
    # Encode each lower bound in integer plane coordinates.
    k, d = -cut.denominator, -cut.numerator
    planes += ((k, 0, 0, d), (0, k, 0, d), (0, 0, k, d))
    polytope = _result(_vertices(planes, HullLimits()), planes)
    return decode_scalar(polytope['geometric_volume'])


def _sectors(pieces):
    result = {}
    for key, normal in SECTORS.items():
        total = _exact(0)
        for triangle, center, weight in pieces:
            polygon = triangle
            for other in SECTORS.values():
                if other == normal:
                    continue
                # Retain points where normal.(x-origin) >= other.(x-origin).
                n = tuple(b - a for a, b in zip(normal, other, strict=True))
                polygon = _clip(polygon, (*n, sum(n) * ORIGIN[0]))
                if len(polygon) < 3:
                    break
            for j in range(1, len(polygon) - 1):
                tri = (polygon[0], polygon[j], polygon[j + 1])
                total += _triangle(tri, center, weight)
        if total.upper or total.lower:
            result[key] = _area(total)
    return result


def _areas(model, graph):
    records = opening_areas(model, graph, '')
    parts = _by_patch(model, graph)
    for record in records.values():
        pieces = [p for pid in record['patches'] for p in parts[pid]]
        sectors = _sectors(pieces)
        if not agree(record['total'], _sum(sectors.values())):
            raise ArithmeticError('Directional areas do not cover the opening')
        record['sectors'] = sectors
        del record['bands']
    return records


def _window(position):
    faces = [i for i, x in enumerate(position) if abs(x + F('0.8')) < F('0.05')]
    if not faces:
        return 'shared'
    (axis,) = faces
    u, v = [
        (x + F('0.8')) // F('0.35') + 1 for i, x in enumerate(position) if i != axis
    ]
    return f'negative_{"xyz"[axis]}_{u}_{v}'


def receive(
    case: str, radius: float, backend: Literal['python', 'rust']
) -> tuple[Model, DFNDData, dict]:
    """Match each reference point to one opening on the registered parent.

    Parameters
    ----------
    case, radius, backend
        Frozen lattice, probe radius in angstroms and strict DFND backend.

    Returns
    -------
    tuple
        Original hull model, DFND data and portable identities.

    Raises
    ------
    ValueError
        The source, parent, reference point or exit identity fails to match.
    """
    if case not in (REGULAR, DISPLACED) or radius not in (0.4, 1.4):
        raise ValueError('Unregistered lattice query')
    reference = receipt(case)
    profile = next(p for p in reference['profiles'] if p['probe_angstroms'] == radius)
    reference_model = catalog_hull_model(catalog.PDBS[case], reference, profile)
    topo, data, model = _receive(case, radius, backend, reference_model)
    catalog.inspect(topo, reference, profile)
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    depth = topo.get_feature_depth_profile(parent.feature_id)
    (component,) = data.dfn.components.wet

    def locate(p):
        row = locate_anchor(data, puw.quantity(list(p), 'nm'), backend=backend)
        if (
            tuple(map(F, row['anchor_nm'])) != p
            or row['fit'] != 'free'
            or row['component_id'] != depth['component_id']
        ):
            raise ValueError('Reference position moved or lost its parent')
        return row

    openings = {}
    remaining = depth['openings'].copy()
    for raw in profile['opening_points_nm']:
        pos = decode_point(raw)
        oid = _opening_at(locate(pos))
        name = _window(pos)
        if name in openings or oid not in remaining:
            raise ValueError('Duplicated window or opening')
        record = remaining.pop(oid)
        openings[name] = dict(
            id=oid,
            witness_nm=list(map(str, pos)),
            mouth=record['mouth_id'],
            patches=record['patch_ids'],
        )
    if remaining or openings.keys() != {'shared', *profile['cube_lattice_windows']}:
        raise ValueError('Incomplete lattice survey')
    if locate(ORIGIN)['hull'] != 'interior':
        raise ValueError('Expected an interior reference position')
    for name in ('+x', '+y', '+z', 'diagonal'):
        direction = SECTORS[name]
        end = along(ORIGIN, direction, hull_distance(model, ORIGIN, direction))
        if _opening_at(locate(end)) != openings['shared']['id']:
            raise ValueError('Positive ray left by a different opening')
    return (
        model,
        data,
        dict(
            case=case,
            probe_A=radius,
            model=model.digest,
            planes=len(domain_planes(model)),
            component=depth['component_id'],
            parent=parent.feature_id,
            family=parent.feature_type,
            max_hops=depth['max_depth_hops'],
            carrier_faces=component.n_wall_faces,
            openings=openings,
            direct_nm3=str(_direct_volume(model)),
        ),
    )


@attributed('dfnd', route='benchlab')
def measure(case: str, radius: float) -> dict:
    """Integrate a complete paired lattice profile.

    Parameters
    ----------
    case, radius
        Frozen lattice and probe radius in angstroms.

    Returns
    -------
    dict
        Geometry in nm units, public ownership, openings and walls.

    Raises
    ------
    ValueError, ArithmeticError
        Geometry, ownership, precision or conservation checks failed.
    """
    model, data, source = receive(case, radius, 'python')
    areas = _areas(model, data.dfn.region_graph)
    cid = source['component']
    row = integrate(model, data)[cid]
    total = _sum(a['total'] for a in areas.values())
    if not agree(total, row['hull']) or F(source['direct_nm3']) > row['raw'][0].lower:
        raise ArithmeticError('Inconsistent hull area or direct volume')
    return dict(
        protocol=PROTOCOL,
        source=source,
        moments=_store(row['raw']),
        openings={
            name: _save(areas[o['id']]) for name, o in source['openings'].items()
        },
        atoms=_save(row['walls']),
        wall=_save(row['wall']),
        hull=_save(row['hull']),
        **observation(model, data, row['raw'], component=cid),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case')
    parser.add_argument('radius', type=float)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, measure(args.case, args.radius))
