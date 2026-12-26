"""Independent pose contacts and occupancy on strict resident carriers."""

from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from .core.probe_regions import ProbeAtlas, dot, sub
from .core.region_volume import _free_carrier_volume
from .core.region_walls import _cuts_ball
from .feature_axial_throat import _steric_atoms
from .feature_volume import _outward, _wet_carriers
from .identity import _digest
from .wall_areas import _measure


def _value(bounds, *, volume=False):
    lo, hi = _outward(*bounds)
    if not 0 <= lo <= hi:
        raise ArithmeticError('Inconsistent occupied volume bounds')
    status = 'unresolved'
    if hi == 0:
        status = 'zero'
    elif lo > 0 and F(hi) - F(lo) <= min(F(1, 10**12), F(lo) / 10**9):
        status = 'bounded'

    def as_value(x):
        return puw.quantity(x, 'nm**3') if volume else x

    return dict(
        status=status,
        interval=(as_value(lo), as_value(hi)),
        value=None if status == 'unresolved' else as_value(float(sum(bounds) / 2)),
    )


def _occupancy_bounds(reference, remaining, *, unchanged=False):
    """Subtract outward, then bound 1 - remaining / reference directly."""
    a, b = reference
    c, d = remaining
    if not (0 <= a <= b and 0 <= c <= d and c <= b):
        raise ArithmeticError('Remaining space contradicts the reference volume')
    occupied = (F(0), F(0)) if unchanged else (max(F(0), a - d), b - c)
    if not b:
        fraction = dict(status='undefined', value=None, interval=None)
    elif not a:
        fraction = dict(status='unresolved', value=None, interval=None)
    else:
        fraction = _value(
            (F(0), F(0)) if unchanged else (max(F(0), 1 - d / a), 1 - c / b)
        )
    return dict(
        reference_volume=_value(reference, volume=True),
        occupied_volume=_value(occupied, volume=True),
        occupied_fraction=fraction,
    )


def _reaches(atlas, ids, atoms):
    vertices = tuple(atlas.xyz[i] for i in ids)
    facets = [
        (plane, tuple(atlas.xyz[j] for j in face))
        for face, plane in atlas.planes(ids).items()
    ]
    return any(_cuts_ball(atlas, i, vertices, facets) for i in atoms)


def _occupancy(data, wall, coords, radii):
    network = data.network
    graph = data.dfn.region_graph
    component = graph['components'][wall['component_id'] - 1]
    tids = tuple(component['tetrahedron_ids'])
    wet = data.dfn.components[f'WET-{component["id"]}']
    if sorted(wet.resident_node_indices) != sorted(tids) or len(set(tids)) != len(tids):
        raise ValueError('Resident tetrahedra disagree with the strict capture')
    reference = ProbeAtlas(network.atom_coords, network.atom_radii, 0)
    n = len(reference.xyz)
    combined = ProbeAtlas(
        [*network.atom_coords, *coords], [*network.atom_radii, *radii], 0
    )
    # Coincident centers retain only the largest ball. Fully contained
    # spheres cannot remove any volume either.
    exposed = []
    for j in combined.sites:
        if j < n:
            continue
        for i in range(n):
            gap = combined.radii[i] - combined.radii[j]
            if gap >= 0:
                delta = sub(combined.xyz[i], combined.xyz[j])
                if dot(delta, delta) <= gap**2:
                    break
        else:
            exposed.append(j)
    shared = []
    before_lo = before_hi = after_lo = after_hi = F(0)
    changed = False
    selected = set(component['region_ids'])
    for tid, ids, _, members in _wet_carriers(network, graph, component):
        if not selected.issuperset(members):
            shared.append(tid)
        u, v = _free_carrier_volume(reference, ids)
        before_lo += u
        before_hi += v
        if exposed and _reaches(combined, ids, exposed):
            changed = True
            u, v = _free_carrier_volume(combined, ids)
        after_lo += u
        after_hi += v
    return dict(
        status='computed',
        method='resident_carrier_power_flux_v1',
        tetrahedron_ids=tids,
        shared_tetrahedron_ids=tuple(shared),
        **_occupancy_bounds(
            (before_lo, before_hi), (after_lo, after_hi), unchanged=not changed
        ),
    )


def _contacts(reference, wall, pose, coords, radii, cutoff):
    atoms = {
        i: (tuple(map(F, p)), F(r))
        for i, p, r in zip(pose['atom_indices'], coords, radii, strict=True)
    }
    correspondence = pose['reference_atom_map']
    for i, j in correspondence.items():
        if i not in atoms or j not in reference or atoms[i] != reference[j]:
            raise ValueError('Mapped pose atom disagrees with the captured reference')
    pairs = []
    limit = F(puw.get_value(cutoff, to_unit='nm')) ** 2
    ordered = sorted(atoms)
    for j in sorted(wall):
        for i in ordered:
            if correspondence.get(i) == j:
                continue
            delta = sub(reference[j][0], atoms[i][0])
            if dot(delta, delta) <= limit:
                pairs.append((j, i))
    per_group = {}
    for group, members in pose['participants'].items():
        subset = set(members)
        per_group[group] = tuple((j, i) for j, i in pairs if i in subset)
    return dict(
        method='distance_at_most_cutoff',
        atom_role='positive_area_wall',
        cutoff=cutoff,
        wall_atom_indices=tuple(sorted(wall)),
        pairs=tuple(pairs),
        by_participant=per_group,
    )


@attributed('component_analysis')
def _evaluate_pose(
    topo,
    feature,
    coordinates,
    radii,
    pose_id,
    cutoff,
    indices,
    frame,
    participants,
    correspondence,
    include,
    alignment,
    pbc,
):
    coords = puw.get_value(coordinates, to_unit='nm')
    sizes = puw.get_value(radii, to_unit='nm')
    if indices is None:
        indices = tuple(range(len(coords)))
    if len(coords) != len(sizes) or len(indices) != len(coords):
        raise ValueError('The pose atom, coordinate and radius axes must agree')
    if participants is None:
        participants = {pose_id: indices}
    if set(indices) != {i for members in participants.values() for i in members}:
        raise ValueError(
            'Participant groups must cover exactly the supplied atom indices'
        )
    pose = dict(
        pose_id=pose_id,
        structure_index=frame,
        atom_indices=indices,
        coordinates=coordinates,
        radii=radii,
        radii_model='provided',
        alignment=alignment,
        pbc=pbc,
        participants=participants,
        reference_atom_map=correspondence,
        key=_digest(
            'pose-nm-v1',
            (
                pose_id,
                frame,
                indices,
                coords,
                sizes,
                alignment,
                pbc,
                participants,
                correspondence,
            ),
        ),
    )
    data = getattr(topo, 'dfnd', None)
    if data is None:
        raise ValueError('Pose evaluation requires a captured DFND result')
    context = data.input_context
    if (
        context is None
        or topo.input_context is None
        or context.source_id != topo.input_context.source_id
    ):
        raise ValueError('Pose evaluation requires the captured source occurrence')
    wall, _, _ = _measure(data, feature, topo=topo)
    contacts = _contacts(
        _steric_atoms(data.network), wall['atoms'], pose, coords, sizes, cutoff
    )
    if not include:
        occupancy = dict(status='not_computed', reason='not_requested')
    elif 'part_of' in wall:
        occupancy = dict(
            status='unsupported', reason='requires_whole_resident_carriers'
        )
    else:
        occupancy = _occupancy(data, wall, coords, sizes)
    return dict(
        method='dfnd_feature_pose_v1',
        feature_id=feature.feature_id,
        feature_type=feature.feature_type,
        component_key=wall['component_key'],
        mesh_key=wall['mesh_key'],
        result_key=wall['result_key'],
        part_of=wall.get('part_of'),
        source_id=context.source_id,
        reference_input=context,
        probe_radius=wall['probe_radius'],
        pose=pose,
        contacts=contacts,
        occupancy=occupancy,
        source_attribution=wall['source_attribution'],
    )
