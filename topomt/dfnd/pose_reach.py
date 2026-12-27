"""Measure an aligned pose against the probe bodies of selected wet parents."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import combinations
from math import floor

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._sweep import _measurement
from .core.body_sweep import _classify
from .core.pose_geometry import (
    _ZERO,
    _Ball,
    _Bounds,
    _domain,
    _intersection,
    _lens,
    _pose_pieces,
    _steric_split,
)
from .core.pose_ownership import _Piece, _prove, _radii
from .core.probe_regions import ProbeAtlas
from .core.shore_reach import _GRID, _projectable
from .dry_sweep import _dry_cells
from .face_contacts import _inventory
from .feature_axial_throat import _steric_atoms
from .feature_beaches import _partitions
from .feature_pose import _pose_atoms, _pose_capture
from .feature_volume import _outward
from .past_beach import _candidates, _targets
from .swept_volume import _owners


def _assign(ball, cell, total, vertices, groups, probe, scale):
    """Enclose each hit, then test for shared and exclusive reach."""
    corners = _projectable(vertices)
    grid = scale * _GRID
    inner2 = max(0, floor(probe * grid) - 2) ** 2
    radius2 = (probe * scale) ** 2
    hits = {}
    trials = {}
    for fid, clouds in groups.items():
        state = _classify(corners, clouds, inner2, radius2)
        if state is True or not state:
            hits[fid] = total if state is True else _ZERO
            continue
        w, lo, hi = _radii(ball, probe, grid, state)
        low = _lens(cell, ball, _Ball(w, lo), total)
        high = _lens(cell, ball, _Ball(w, hi), total)
        hits[fid] = _Bounds(low.lower, high.upper).clip(F(0), total.upper)
        if high.upper and low != total:
            trials[fid] = w, lo, hi

    def intersect(members):
        return _intersection(cell, (ball, *(_Ball(*trials[i][:2]) for i in members)))

    return _prove(ball, total, hits, trials, intersect)


def _account(data, atlas, probe, owners, reference, balls, window, depth):
    planes = _domain(data.network, atlas, window)
    whole = outside = clash = occupied = _ZERO
    pieces = []
    for ball, cell, full, exterior, inside in _pose_pieces(balls, planes):
        whole += full
        outside += exterior
        if not inside.upper:
            continue
        blocked, available = _steric_split(cell, ball, inside, atlas, reference)
        clash += blocked
        occupied += available
        if available.upper:
            pieces.append((ball, cell, inside, blocked))

    # Clip only the targets. Retain source centers beyond the reporting box
    # and all in-hull targets, including the portions in dry tetrahedra.
    targets = {
        i: tuple(tuple(x * atlas.scale for x in p) for p in sorted(cell[0]))
        for i, (_, cell, _, _) in enumerate(pieces)
    }
    sources = {}
    for fid, owner in owners.items():
        if not targets:
            break
        parts = _partitions(
            data.network, data.dfn.region_graph, atlas, set(owner['region_ids'])
        )
        sources[fid] = _candidates(atlas, parts, targets, probe * atlas.scale, depth)
    proof = _Piece.empty(owners, _ZERO)
    for i, (ball, cell, inside, blocked) in enumerate(pieces):
        groups = {fid: clouds[i] for fid, clouds in sources.items()}
        part = _assign(ball, cell, inside, targets[i], groups, probe, atlas.scale)
        # No interior point of a probe body clashes. Subtract clashes from
        # the empty owner set on this piece only, before disjoint summation.
        empty = part.known.pop((), F(0)) - blocked.upper
        if empty > 0:
            part.known[()] = empty
        proof.add(part)
    subtotal = outside + clash + occupied
    if whole.upper <= 0 or subtotal.upper < whole.lower or subtotal.lower > whole.upper:
        raise ArithmeticError('Clipped pieces do not account for the whole pose')
    return whole, outside, clash, occupied, proof


def _volumes(whole, outside, clash, occupied, proof, budget):
    """Expose disjoint classes with one uncertainty budget, never one per hit."""
    rest = occupied.upper - sum(proof.known.values(), F(0))
    if rest < 0:
        raise ArithmeticError('Certified reach exceeds occupied volume')
    width = whole.lower * F(budget)

    def measure(bounds):
        return _measurement((bounds.lower, bounds.upper), 1, width, dimension=3)

    def allocated(lower, upper):
        return _Bounds(lower, min(upper, lower + rest))

    hits = {i: v.clip(F(0), occupied.upper) for i, v in proof.hits.items()}
    union = sum((v for k, v in proof.known.items() if k), F(0))
    reached = allocated(union, sum(v.upper for v in hits.values())).clip(
        proof.union_lower, occupied.upper
    )
    complement = occupied - reached
    missed = allocated(proof.known.get((), F(0)), complement.upper).clip(
        complement.lower, occupied.upper
    )
    shared = allocated(
        sum((v for k, v in proof.known.items() if len(k) > 1), F(0)),
        min(proof.shared_upper, reached.upper),
    )
    # Do not allocate exponentially many rows for a large selection.
    # Any omitted key has zero certified minimum and at most 'rest'.
    keys = set(proof.known) | {()} | {(i,) for i in hits}
    if len(hits) <= 3:
        for n in range(2, len(hits) + 1):
            keys.update(combinations(sorted(hits), n))
    sets = {}
    for key in sorted(keys):
        if not key:
            sets[key] = measure(missed)
            continue
        cap = shared.upper if len(key) > 1 else reached.upper
        cap = min(cap, *(hits[i].upper for i in key))
        sets[key] = measure(allocated(proof.known.get(key, F(0)), cap))
    return dict(
        status='bounded' if rest <= width else 'unresolved',
        pose_volume=measure(whole),
        outside=measure(outside),
        clash=measure(clash),
        reached=measure(reached),
        unreached=measure(missed),
        occupied=measure(occupied),
        shared=measure(shared),
        by_feature={i: measure(v) for i, v in hits.items()},
        by_owner_set=sets,
        owner_sets_complete=len(sets) == 2 ** len(hits),
        unresolved_upper=puw.quantity(_outward(F(0), rest)[1], 'nm**3'),
    )


@attributed('component_analysis')
def _evaluate_pose_reach(topo, features, prepared_pose, window, source_depth, budget):
    data = _pose_capture(topo)
    view = _inventory(data, None, None)
    probe = F(view['probe_radius_nm'])
    if probe <= 0 or data.dfn.region_graph['contact'] != 'strict_positive_clearance':
        raise ValueError('Pose reach requires a strict DFND result at positive radius')
    owners = _owners(data, topo, features, view['cells'])
    pose, coordinates, sizes = prepared_pose
    network = data.network
    reference = _steric_atoms(network)
    atoms = _pose_atoms(reference, pose, coordinates, sizes)
    atlas = ProbeAtlas(network.atom_coords, network.atom_radii, probe)
    _targets(data, atlas, _dry_cells(data, view['result_key']), include_wet=True)
    box = None
    if window is not None:
        box = tuple(tuple(map(F, p)) for p in puw.get_value(window, to_unit='nm'))
    whole, outside, clash, occupied, proof = _account(
        data,
        atlas,
        probe,
        owners,
        tuple(_Ball(*reference[i]) for i in network.atom_indices_map),
        tuple(_Ball(*a) for a in atoms.values()),
        box,
        source_depth,
    )
    return dict(
        **_volumes(whole, outside, clash, occupied, proof, budget),
        method='dfnd_pose_reach_v1',
        component_keys={fid: owner['component_key'] for fid, owner in owners.items()},
        mesh_key=view['mesh_key'],
        result_key=view['result_key'],
        source_id=data.input_context.source_id,
        reference_input=data.input_context,
        pose=pose,
        probe_radius=puw.quantity(float(probe), 'nm'),
        connectivity_policy='shared_faces',
        window=window,
        source_depth=source_depth,
        joint_partial_limit=3,
        max_unresolved_fraction=budget,
        source_attribution=deepcopy(view['source_attribution']),
    )
