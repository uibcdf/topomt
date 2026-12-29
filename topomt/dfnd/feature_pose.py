"""Independent pose contacts and occupancy on strict resident carriers."""

from copy import deepcopy
from dataclasses import dataclass
from fractions import Fraction as F
from typing import Any

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.topography.input_context import InputContext
from topomt.topography.pose import FeaturePoseEvaluator
from topomt.topography.relations import PartOf

from .core.probe_regions import ProbeAtlas, dot, height, sub
from .core.region_volume import _free_carrier_volume
from .core.region_walls import _cuts_ball
from .core.section_partition import _clipped_free_carrier_volume, _clipped_solid
from .feature_axial_chambers import _chamber_plane, _lattice_cuts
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


def _reaches(atlas, ids, atoms, clip):
    vertices = tuple(atlas.xyz[i] for i in ids)
    facets = [
        (plane, tuple(atlas.xyz[j] for j in face))
        for face, plane in atlas.planes(ids).items()
    ]
    if clip is not None:
        vertices, facets = _clipped_solid(facets, clip)
        if not vertices:
            raise ArithmeticError('A split carrier has lost its chamber portion')
    return any(_cuts_ball(atlas, i, vertices, facets) for i in atoms)


@dataclass(frozen=True)
class _Carrier:
    tid: int
    ids: tuple[int, ...]
    split: bool
    reference: tuple[F, F]


@dataclass(frozen=True)
class _Domain:
    carriers: tuple[_Carrier, ...]
    shared: tuple[int, ...]
    planes_nm: tuple[tuple[tuple[int, ...], int], ...]

    def __setstate__(self, state):
        # Evaluators captured before serial registration stored one optional cut.
        if 'plane_nm' in state:
            plane = state.pop('plane_nm')
            state['planes_nm'] = () if plane is None else (plane,)
        for field, value in state.items():
            object.__setattr__(self, field, value)


@dataclass(frozen=True)
class _PoseReference:
    """Keep immutable support and atom evidence, without a live registry."""

    feature_id: str
    feature_type: str
    component_key: str
    mesh_key: str
    result_key: str
    part_of: PartOf | None
    context: InputContext
    probe_nm: float
    wall: tuple[int, ...]
    atoms: dict[int, tuple[tuple[F, ...], F]]
    domain: _Domain | dict[str, Any]
    allow_shared: bool
    source_attribution: dict[str, Any] | None


def _empty(atlas, ids, clip):
    if clip is None:
        return _free_carrier_volume(atlas, ids)
    return _clipped_free_carrier_volume(atlas, ids, clip)


def _prepare_domain(data, wall, allow_shared):
    network = data.network
    graph = data.dfn.region_graph
    (component,) = (c for c in graph['components'] if c['id'] == wall['component_id'])
    tids = tuple(component['tetrahedron_ids'])
    wet = data.dfn.components[f'WET-{component["id"]}']
    if sorted(wet.resident_node_indices) != sorted(tids) or len(set(tids)) != len(tids):
        raise ValueError('Resident tetrahedra disagree with the strict capture')
    selected = set(component['region_ids'])
    rows = tuple(_wet_carriers(network, graph, component))
    shared = tuple(
        tid for tid, _, _, members in rows if not selected.issuperset(members)
    )
    planes_nm = (
        tuple(_chamber_plane(p) for p in wall['part_of'].portals)
        if 'part_of' in wall
        else ()
    )
    if shared and (not allow_shared or planes_nm):
        return dict(
            status='unsupported',
            reason='shared_resident_carriers',
            shared_tetrahedron_ids=shared,
        )
    reference = ProbeAtlas(network.atom_coords, network.atom_radii, 0)
    cuts = _lattice_cuts(planes_nm, reference)
    carriers = []
    for tid, ids, _, _ in rows:
        split = False
        if cuts is not None:
            distances = [
                [height(plane, reference.xyz[i]) for i in ids] for plane in cuts
            ]
            if any(min(values) >= 0 for values in distances):
                continue
            split = any(max(values) > 0 for values in distances)
        bounds = _empty(reference, ids, cuts if split else None)
        carriers.append(_Carrier(tid, ids, split, bounds))
    if not carriers:
        raise ArithmeticError('Missing resident support on the selected side')
    return _Domain(tuple(carriers), shared, planes_nm)


def _pose_capture(topo):
    """Require one source occurrence and its original local-to-source map."""
    data = getattr(topo, 'dfnd', None)
    if data is None:
        raise ValueError('Pose evaluation requires a captured DFND result')
    context = data.input_context
    if (
        context is None
        or topo.input_context is None
        or data.network.input_context is None
        or context.source_id != topo.input_context.source_id
        or context.source_id != data.network.input_context.source_id
        or tuple(context.atom_indices) != tuple(data.network.atom_indices_map)
    ):
        raise ValueError('Pose evaluation requires the captured source occurrence')
    return data


def _prepare_reference(topo, feature, include, allow_shared) -> _PoseReference:
    data = _pose_capture(topo)
    context = data.input_context
    wall, _, _ = _measure(data, feature, topo=topo)
    domain = (
        _prepare_domain(data, wall, allow_shared)
        if include
        else dict(status='not_computed', reason='not_requested')
    )
    return _PoseReference(
        feature_id=feature.feature_id,
        feature_type=feature.feature_type,
        component_key=wall['component_key'],
        mesh_key=wall['mesh_key'],
        result_key=wall['result_key'],
        part_of=wall.get('part_of'),
        context=context,
        probe_nm=data.dfn.query.probe_radius,
        wall=tuple(sorted(wall['atoms'])),
        atoms=_steric_atoms(data.network),
        domain=domain,
        allow_shared=allow_shared,
        source_attribution=deepcopy(wall['source_attribution']),
    )


@attributed('component_analysis')
def _pose_evaluator(topo, feature, include, allow_shared):
    return FeaturePoseEvaluator(
        _prepare_reference(topo, feature, include, allow_shared)
    )


def _occupancy(context, domain, coords, radii):
    if not isinstance(domain, _Domain):
        return dict(domain)
    n = len(context.atom_indices)
    combined = ProbeAtlas(
        [*puw.get_value(context.coordinates, to_unit='nm'), *coords],
        [*puw.get_value(context.radii, to_unit='nm'), *radii],
        0,
    )
    cuts = _lattice_cuts(domain.planes_nm, combined)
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
    before_lo = before_hi = after_lo = after_hi = F(0)
    changed = False
    for carrier in domain.carriers:
        u, v = carrier.reference
        before_lo += u
        before_hi += v
        clip = cuts if carrier.split else None
        if v and exposed and _reaches(combined, carrier.ids, exposed, clip):
            changed = True
            u, v = _empty(combined, carrier.ids, clip)
        after_lo += u
        after_hi += v
    return dict(
        status='computed',
        method='resident_carrier_power_flux_v1'
        if cuts is None
        else 'axial_chamber_power_flux_v1',
        tetrahedron_ids=tuple(c.tid for c in domain.carriers),
        clipped_tetrahedron_ids=tuple(c.tid for c in domain.carriers if c.split),
        shared_tetrahedron_ids=domain.shared,
        **_occupancy_bounds(
            (before_lo, before_hi), (after_lo, after_hi), unchanged=not changed
        ),
    )


def _pose_atoms(reference, pose, coords, radii):
    """Check explicit atom correspondence before either geometric query."""
    atoms = {
        i: (tuple(map(F, p)), F(r))
        for i, p, r in zip(pose['atom_indices'], coords, radii, strict=True)
    }
    correspondence = pose['reference_atom_map']
    for i, j in correspondence.items():
        if i not in atoms or j not in reference or atoms[i] != reference[j]:
            raise ValueError('Mapped pose atom disagrees with the captured reference')
    return atoms


def _contacts(reference, wall, pose, coords, radii, cutoff):
    atoms = _pose_atoms(reference, pose, coords, radii)
    correspondence = pose['reference_atom_map']
    pairs = []
    limit = F(puw.get_value(cutoff, to_unit='nm')) ** 2
    ordered = sorted(atoms)
    for j in wall:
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
        wall_atom_indices=wall,
        pairs=tuple(pairs),
        by_participant=per_group,
    )


def _pose_input(
    coordinates,
    radii,
    pose_id,
    indices,
    frame,
    participants,
    correspondence,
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
    return pose, coords, sizes


@attributed('component_analysis')
def _apply_pose(reference, prepared_pose, cutoff, *, reference_attribution=None):
    pose, coords, sizes = prepared_pose
    contacts = _contacts(reference.atoms, reference.wall, pose, coords, sizes, cutoff)
    occupancy = _occupancy(reference.context, reference.domain, coords, sizes)
    return dict(
        method='dfnd_feature_pose_v1',
        feature_id=reference.feature_id,
        feature_type=reference.feature_type,
        component_key=reference.component_key,
        mesh_key=reference.mesh_key,
        result_key=reference.result_key,
        part_of=reference.part_of,
        source_id=reference.context.source_id,
        reference_input=reference.context,
        probe_radius=puw.quantity(reference.probe_nm, 'nm'),
        pose=pose,
        contacts=contacts,
        allow_shared_carriers=reference.allow_shared,
        occupancy=occupancy,
        source_attribution=deepcopy(reference.source_attribution),
        reference_attribution=reference_attribution,
    )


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
    allow_shared,
    alignment,
    pbc,
):
    prepared_pose = _pose_input(
        coordinates,
        radii,
        pose_id,
        indices,
        frame,
        participants,
        correspondence,
        alignment,
        pbc,
    )
    reference = _prepare_reference(topo, feature, include, allow_shared)
    return _apply_pose(reference, prepared_pose, cutoff)
