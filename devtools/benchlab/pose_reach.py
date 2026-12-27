"""Attribute an aligned pose to the probe bodies of selected DFND parents."""

from collections.abc import Mapping
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import floor
from types import MappingProxyType

from devtools.benchlab import pose_intersections
from devtools.benchlab.fixed_pose_space import FixedPoseBalance, _balances
from devtools.benchlab.junction_profiles import _clipped_power_cells, _integral
from devtools.benchlab.pose_intersections import _greater_power
from devtools.benchlab.probe_access_volumes import _check_model, _clip, _domain
from devtools.reference_validator.model import Atom, Box, Model, point, scalar
from devtools.reference_validator.power_contracts import _box_planes
from devtools.reference_validator.verify._interval import _exact, _Interval
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.polytope import _canonical
from topomt import Topography
from topomt._ackredit import attributed
from topomt.dfnd.core._homogeneous import cartesian
from topomt.dfnd.core.body_sweep import _classify
from topomt.dfnd.core.pose_ownership import _Piece, _prove, _radii
from topomt.dfnd.core.probe_regions import ProbeAtlas, dot, sub
from topomt.dfnd.core.shore_reach import _GRID, _projectable
from topomt.dfnd.dry_sweep import _dry_cells
from topomt.dfnd.face_contacts import _inventory
from topomt.dfnd.feature_beaches import _partitions
from topomt.dfnd.past_beach import _candidates, _targets
from topomt.dfnd.swept_volume import _owners


@dataclass(frozen=True)
class PoseReach:
    """Bounds in nm³ for one captured selection and one aligned pose.

    Each sorted key in `certified` names the complete set of covering
    parents. The empty key denotes occupied space beyond this selection.
    Values are lower bounds. The remaining budget is shared by all keys.
    """

    balance: FixedPoseBalance
    result_key: str
    mesh_key: str
    component_keys: Mapping[str, str]
    source_depth: int
    target_depth: int
    use_cap_bounds: bool
    use_intersection_bounds: bool
    max_unresolved_fraction: F
    certified: Mapping[tuple[str, ...], F]
    by_feature: Mapping[str, _Interval]
    unresolved_upper: F
    _union_lower: F
    _shared_upper: F
    status: str

    def _bounds(self, predicate):
        lo = sum((v for k, v in self.certified.items() if predicate(k)), F(0))
        return _Interval(lo, lo + self.unresolved_upper)

    def volume_for(self, *owners: str) -> _Interval:
        """Bound the volume reached by exactly these parents in nm³.

        Parameters
        ----------
        *owners
            Distinct selected IDs, or none for unreached occupied space.

        Returns
        -------
        _Interval
            Outward volume bounds including the common uncertainty budget.

        Raises
        ------
        ValueError
            Duplicate or unselected owner.
        """
        if len(set(owners)) != len(owners) or set(owners) - self.component_keys.keys():
            raise ValueError('Expected distinct owners from this selection')
        key = tuple(sorted(owners))
        bounds = self._bounds(lambda k: k == key)
        if not key:
            complement = self.balance.occupied - self.reached
            return bounds.clip(complement.lower, complement.upper)
        limit = min(self.by_feature[i].upper for i in key)
        if len(key) > 1:
            limit = min(limit, self._shared_upper)
        return bounds.clip(F(0), limit)

    @property
    def reached(self) -> _Interval:
        """Volume reached by any selected parent, counting every point once."""
        upper = sum((v.upper for v in self.by_feature.values()), F(0))
        return self._bounds(bool).clip(self._union_lower, upper)

    @property
    def shared(self) -> _Interval:
        """Volume reached by at least two selected parents, counted once."""
        return self._bounds(lambda k: len(k) > 1).clip(F(0), self._shared_upper)


@dataclass(frozen=True)
class _Refinement:
    source_depth: int
    target_depth: int
    use_cap_bounds: bool
    use_intersection_bounds: bool
    max_unresolved_fraction: F


def _inside(cell, scale, ball):
    size, outside = _integral(cell, scale, ball, F(0))
    return _exact(size) - outside


def _lens(cell, scale, ball, other, total):
    """Integrate the intersection on two sides of the radical plane."""
    d2 = _squared(ball.center, other.center)
    if d2 >= (ball.radius + other.radius) ** 2:
        return _exact(0)
    if d2 <= (ball.radius - other.radius) ** 2:
        return total if other.radius >= ball.radius else _inside(cell, scale, other)
    # Inside both balls iff their larger power is nonpositive. On the
    # side where the pose has smaller power, integrate the other ball.
    plane = _greater_power(other, ball, scale)
    near = _clip(cell, [(plane[:3], plane[3])])
    far = _clip(cell, [(tuple(-v for v in plane[:3]), -plane[3])])
    return (_inside(near, scale, other) + _inside(far, scale, ball)).clip(
        F(0), total.upper
    )


def _hit(cell, scale, ball, total, corners, sources, probe, grid):
    state = _classify(
        corners,
        sources,
        max(0, floor(probe * grid) - 2) ** 2,
        (probe * F(grid, _GRID)) ** 2,
    )
    if state is True:
        return total, None
    if not state:
        return _exact(0), None
    w, lo, hi = _radii(ball, probe, grid, state)
    low = _lens(cell, scale, ball, Atom(0, w, lo), total)
    high = _lens(cell, scale, ball, Atom(0, w, hi), total)
    bounds = _Interval(low.lower, high.upper).clip(F(0), total.upper)
    return bounds, (w, lo, hi) if high.upper and low != total else None


def _pose_pieces(balance):
    """Use one power partition across all pose atoms, before attribution."""
    pose = balance.pose
    atlas = ProbeAtlas([a.center for a in pose], [a.radius for a in pose], 0)
    domain = _domain(balance.reference, atlas.scale, balance.section)
    for i, raw in _clipped_power_cells(atlas, domain):
        ball = pose[i]
        box = Box(
            point([x - ball.radius for x in ball.center]),
            point([x + ball.radius for x in ball.center]),
        )
        cell = _clip(raw, [(p[:3], p[3] * atlas.scale) for p in _box_planes(box)])
        if not cell:
            continue
        total = _inside(cell, atlas.scale, ball)
        if total.upper:
            yield ball, box, cell, atlas.scale, total


def _assign(cell, scale, ball, total, groups, probe, source_scale, depth, policy):
    """Keep joint lower bounds before and after a spatial cut."""
    vertices = [cartesian(x) for x in {p for face in cell for p in face}]
    corners = _projectable(
        tuple(F(x * source_scale, scale) for x in v) for v in vertices
    )
    hits = {}
    trials = {}
    for fid, clouds in groups.items():
        hits[fid], trial = _hit(
            cell, scale, ball, total, corners, clouds, probe, source_scale * _GRID
        )
        if trial is not None:
            trials[fid] = trial

    def intersect(members):
        return pose_intersections._intersection(
            cell, scale, (ball, *(Atom(0, *trials[i][:2]) for i in members))
        )

    proved = _prove(
        ball,
        total,
        hits,
        trials,
        intersect if policy.use_intersection_bounds else None,
        use_caps=policy.use_cap_bounds,
    )
    centers = {w for w, _, _ in trials.values()}
    if not depth or len(centers) < 2:
        return proved

    # Bisect the projected range perpendicular to the most distant pair
    # of partial witnesses, independent of the order of the selected IDs.
    a, b = max(combinations(sorted(centers), 2), key=lambda pair: _squared(*pair))
    normal = sub(b, a)
    projection = [dot(normal, v) for v in vertices]
    if max(projection) == min(projection):
        return proved
    plane = _canonical((*normal, F(max(projection) + min(projection), 2)))
    combined = _Piece.empty(groups, _exact(0))
    check = _exact(0)
    for sign in (-1, 1):
        half = _clip(cell, [(tuple(sign * v for v in plane[:3]), sign * plane[3])])
        part = _inside(half, scale, ball)
        check += part
        if not part.upper:
            continue
        child = _assign(
            half, scale, ball, part, groups, probe, source_scale, depth - 1, policy
        )
        combined.add(child)
    if check.upper < total.lower or check.lower > total.upper:
        raise ArithmeticError('Pose bisection lost volume')
    proved.tighten(combined)
    return proved


def _account(data, atlas, owners, balances, policy):
    # Pose cells use their own coordinate scale. DFND cloud generation
    # receives targets on the reference atlas scale, including dry space.
    # Pose atom IDs may repeat across poses. Only the local position of
    # each piece in this batch is a unique target for candidate lookup.
    pieces = [
        (j, piece)
        for j, balance in enumerate(balances)
        for piece in _pose_pieces(balance)
    ]
    targets = {
        i: tuple(tuple(x * atlas.scale for x in p) for p in box.vertices)
        for i, (_, (_, box, *_)) in enumerate(pieces)
    }
    graph = data.dfn.region_graph
    probe = balances[0].reference.probe
    groups = {}
    for fid, owner in owners.items():
        parts = _partitions(data.network, graph, atlas, set(owner['region_ids']))
        groups[fid] = _candidates(
            atlas, parts, targets, probe * atlas.scale, policy.source_depth
        )
    results = [_Piece.empty(owners, _exact(0)) for _ in balances]
    inside = [_exact(0) for _ in balances]
    for i, (j, (ball, _, cell, scale, total)) in enumerate(pieces):
        selected = {fid: clouds[i] for fid, clouds in groups.items()}
        proof = _assign(
            cell,
            scale,
            ball,
            total,
            selected,
            probe,
            atlas.scale,
            policy.target_depth,
            policy,
        )
        results[j].add(proof)
        inside[j] += total
    for result, subtotal, balance in zip(results, inside, balances, strict=True):
        _restrict_to_occupied(result, subtotal, balance)
    return results


def _restrict_to_occupied(result, inside, balance):
    full = inside + balance.outside
    if full.upper < balance.pose_volume.lower or full.lower > balance.pose_volume.upper:
        raise ArithmeticError('Pose pieces do not account for the complete pose')
    # Probe interiors always avoid reference balls. Every clash belongs
    # to the empty owner set before restricting it to empty reference space.
    unclaimed = result.known.pop((), F(0)) - balance.clash.upper
    if unclaimed > 0:
        result.known[()] = unclaimed
    for fid, hit in result.hits.items():
        result.hits[fid] = hit.clip(F(0), balance.occupied.upper)


@attributed('geometry', route='benchlab', retain=False)
def measure_pose_reach(
    topo: Topography,
    feature_ids: tuple[str, ...],
    reference: Model,
    pose: tuple[Atom, ...],
    *,
    section: Box | None = None,
    source_depth: int = 0,
    target_depth: int = 1,
    use_cap_bounds: bool = False,
    use_intersection_bounds: bool = False,
    max_unresolved_fraction: F = F(1, 10**8),
) -> PoseReach:
    """Bound the selected owners of occupied space in one aligned frame.

    Parameters
    ----------
    topo
        Captured strict DFND reference in the same Cartesian frame.
    feature_ids
        Distinct wet parents. Exclusivity is relative to this selection.
    reference
        Exact received atoms, probe and center hull in nm.
    pose
        Aligned external balls in nm, with distinct participant indices.
    section
        Optional fixed reporting box in nm. All selected sources remain active.
    source_depth
        Additional source splits per path, from zero to six.
    target_depth
        Maximum joint cuts per pose cell path, from zero to six.
    use_cap_bounds
        Also test for disjoint hit or miss directions before each cut.
        Set target_depth to zero to evaluate the directional proof alone.
    use_intersection_bounds
        Integrate joint inner witnesses for two or three partial owners
        on each piece unless the directional test already suffices.
        Other counts keep the original bounds. Each requested spatial
        cut can add further intersection calculations.
    max_unresolved_fraction
        Permitted common remainder as a fraction of the entire pose.
        This acceptance test does not trigger extra refinement.

    Returns
    -------
    PoseReach
        Lower bounds by owner set in nm³ and one remaining budget.
        An unresolved result retains every certified contribution.

    Raises
    ------
    ValueError
        Invalid selection, budget, model, support or pose geometry.
    ArithmeticError
        A geometric enclosure or a volume balance failed.

    Examples
    --------
    >>> row = measure_pose_reach(topo, ('POC-1','POC-2'), model, pose)  # doctest: +SKIP
    >>> row.volume_for('POC-1','POC-2')  # doctest: +SKIP
    """
    return measure_pose_batch(
        topo,
        feature_ids,
        reference,
        (tuple(pose),),
        section=section,
        source_depth=source_depth,
        target_depth=target_depth,
        use_cap_bounds=use_cap_bounds,
        use_intersection_bounds=use_intersection_bounds,
        max_unresolved_fraction=max_unresolved_fraction,
    )[0]


@attributed('geometry', route='benchlab', retain=False)
def measure_pose_batch(
    topo: Topography,
    feature_ids: tuple[str, ...],
    reference: Model,
    poses: tuple[tuple[Atom, ...], ...],
    *,
    section: Box | None = None,
    source_depth: int = 0,
    target_depth: int = 1,
    use_cap_bounds: bool = False,
    use_intersection_bounds: bool = False,
    max_unresolved_fraction: F = F(1, 10**8),
) -> tuple[PoseReach, ...]:
    """Evaluate several separate poses against one selected set of parents.

    Parameters
    ----------
    topo, feature_ids, reference
        Registered parents and matching frozen input as in measure_pose_reach.
    poses
        Nonempty tuple of aligned poses in nm. Keep batches small because
        all clipped targets are retained until their sources are assigned.
    section, source_depth, target_depth, use_cap_bounds, use_intersection_bounds, max_unresolved_fraction
        One observation window and refinement policy. Each pose has its
        own uncertainty budget relative to its full volume.

    Returns
    -------
    tuple of PoseReach
        Individual results in input order. No cache survives this call.

    Raises
    ------
    ValueError
        Any pose, source or requested budget is invalid.
    ArithmeticError
        An enclosure or volume check failed.

    Examples
    --------
    >>> rows = measure_pose_batch(topo, ids, model, (pose_a, pose_b))  # doctest: +SKIP
    """
    if (
        not isinstance(feature_ids, tuple)
        or not feature_ids
        or any(not isinstance(i, str) for i in feature_ids)
        or len(set(feature_ids)) != len(feature_ids)
    ):
        raise ValueError('Select distinct wet parents')
    if type(use_cap_bounds) is not bool:
        raise ValueError('Expected a boolean cap policy')
    if type(use_intersection_bounds) is not bool:
        raise ValueError('Expected a boolean intersection policy')
    budget = scalar(max_unresolved_fraction)
    if (
        not 0 <= budget <= 1
        or type(source_depth) is not int
        or not 0 <= source_depth <= 6
        or type(target_depth) is not int
        or not 0 <= target_depth <= 6
    ):
        raise ValueError('Invalid depth or unresolved fraction')
    data = getattr(topo, 'dfnd', None)
    if data is None or reference.probe <= 0:
        raise ValueError('Expected a strict DFND result at a positive radius')
    _check_model(data, reference)
    view = _inventory(data, None, None)
    frame = view['structure_index']
    if frame is None:
        frame = data.dfn.parameters['mesh_config']['structure_indices']
        if isinstance(frame, (tuple, list)) and len(frame) == 1:
            frame = frame[0]
    if frame != reference.frame_index:
        raise ValueError('The captured DFND frame differs from the reference')
    features = [topo.get_feature_by_id(i) for i in sorted(feature_ids)]
    owners = _owners(data, topo, features, view['cells'])
    atlas = ProbeAtlas(
        data.network.atom_coords, data.network.atom_radii, reference.probe
    )
    _targets(data, atlas, _dry_cells(data, view['result_key']), include_wet=True)
    balances = _balances(reference, poses, section)
    policy = _Refinement(
        source_depth, target_depth, use_cap_bounds, use_intersection_bounds, budget
    )
    proofs = _account(data, atlas, owners, balances, policy)
    return tuple(
        _report(balance, proof, view, owners, policy)
        for balance, proof in zip(balances, proofs, strict=True)
    )


def _report(balance, proof, view, owners, policy):
    rest = balance.occupied.upper - sum(proof.known.values(), F(0))
    if rest < 0:
        raise ArithmeticError('Certified reach exceeds occupied volume')
    return PoseReach(
        balance=balance,
        result_key=view['result_key'],
        mesh_key=view['mesh_key'],
        component_keys=MappingProxyType(
            {fid: owner['component_key'] for fid, owner in owners.items()}
        ),
        source_depth=policy.source_depth,
        target_depth=policy.target_depth,
        use_cap_bounds=policy.use_cap_bounds,
        use_intersection_bounds=policy.use_intersection_bounds,
        max_unresolved_fraction=policy.max_unresolved_fraction,
        certified=MappingProxyType(dict(proof.known)),
        by_feature=MappingProxyType(proof.hits),
        unresolved_upper=rest,
        _union_lower=proof.union_lower,
        _shared_upper=proof.shared_upper,
        status='bounded'
        if rest <= policy.max_unresolved_fraction * balance.pose_volume.lower
        else 'unresolved',
    )
