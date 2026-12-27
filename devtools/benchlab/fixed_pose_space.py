"""BenchLab study of aligned pose volumes on a frozen physical window."""

from dataclasses import dataclass
from fractions import Fraction as F

from devtools.benchlab.junction_profiles import _clipped_power_cells, _integral
from devtools.benchlab.probe_access_volumes import _domain, _faces_and_volume
from devtools.reference_validator.model import Atom, Box, Model, point, record_digest
from devtools.reference_validator.power_contracts import _box_planes, domain_planes
from devtools.reference_validator.verify._interval import _exact, _Interval
from devtools.reference_validator.verify.geometry import _squared, volume
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import ProbeAtlas, dot


@dataclass(frozen=True)
class FixedPoseBalance:
    """Aligned single-frame inputs, rational nm³ bounds and two unitless ratios."""

    reference: Model
    pose: tuple[Atom, ...]
    section: Box | None
    domain_key: str
    empty: _Interval
    pose_volume: _Interval
    occupied: _Interval
    clash: _Interval
    outside: _Interval
    space_fraction: _Interval | None
    pose_fraction: _Interval


def _free(reference, section, sites, size):
    """Integrate outside all unexpanded balls on the original domain."""
    if not sites or not size:
        return _exact(size)
    atlas = ProbeAtlas([a.center for a in sites], [a.radius for a in sites], 0)
    # Only the integration sites change. In particular an external
    # participant cannot enlarge the observation hull.
    domain = _domain(reference, atlas.scale, section)
    covered = F(0)
    free = _exact(0)
    for i, cell in _clipped_power_cells(atlas, domain):
        geometric, integral = _integral(cell, atlas.scale, sites[i], F(0))
        covered += geometric
        free += integral
    if covered != size:
        raise ArithmeticError('Power cells do not partition the frozen window')
    return free.clip(F(0), size)


def _pose_volume(pose):
    """Enclose the entire union even when the reference cuts a pose ball."""
    bounds = Box(
        point([min(a.center[k] - a.radius for a in pose) for k in range(3)]),
        point([max(a.center[k] + a.radius for a in pose) for k in range(3)]),
    )
    extent = Model.from_spheres(
        [a.center for a in pose],
        [a.radius for a in pose],
        0,
        domain=bounds,
    )
    size = volume(bounds)
    return _exact(size) - _free(extent, None, pose, size)


def _contained(atom, planes):
    for *n, offset in planes:
        d = offset - dot(n, atom.center)
        if d < 0 or d * d < atom.radius**2 * dot(n, n):
            return False
    return True


def _separated(atom, planes):
    for *n, offset in planes:
        d = dot(n, atom.center) - offset
        if d > 0 and d * d >= atom.radius**2 * dot(n, n):
            return True
    return False


def _fraction(part, whole):
    if whole.lower <= 0:
        raise ArithmeticError('Unresolved positive denominator')
    return (part / whole).clip(F(0), F(1))


@attributed('geometry', route='benchlab', retain=False)
def fixed_pose_balance(
    reference: Model,
    pose: tuple[Atom, ...],
    *,
    section: Box | None = None,
) -> FixedPoseBalance:
    """Measure the pose union against the empty part of a given spatial domain.

    Parameters
    ----------
    reference
        Frozen atom balls and finite reporting domain in nm. The probe
        remains part of the context. Both ball unions use zero expansion.
    pose
        Nonempty aligned participant balls in nm with their own ID space.
        No periodicity, coordinate fitting or automatic feature assignment.
    section
        Optional box in nm intersected with the reporting domain.

    Returns
    -------
    FixedPoseBalance
        Outward intervals before any acceptance test. The space fraction
        is undefined when there is provably no empty space. Narrow bounds
        touching zero still leave positive occupancy unresolved.

    Raises
    ------
    ValueError
        Participant identity, radii or a geometric interval is invalid.
    ArithmeticError
        Integration fails, the partition is incomplete or a denominator
        cannot be distinguished from zero.

    Examples
    --------
    >>> model = Model.from_spheres([], [], 0, domain=Box((-1,)*3, (1,)*3))
    >>> row = fixed_pose_balance(model, (Atom(0, (0,0,0), F(1,4)),))
    >>> row.empty.lower == 8 and row.outside.upper == 0
    True
    """
    return _balances(reference, (tuple(pose),), section)[0]


def _balances(reference, poses, section):
    """Integrate the empty reference once for a fixed window and pose batch."""
    if not isinstance(poses, tuple) or not poses:
        raise ValueError('Expected a nonempty tuple of poses')
    for pose in poses:
        if (
            not isinstance(pose, tuple)
            or not pose
            or any(not isinstance(a, Atom) or a.radius <= 0 for a in pose)
        ):
            raise ValueError('Use at least one positive-radius pose ball')
        if len({a.source_id for a in pose}) != len(pose):
            raise ValueError('Duplicate participant atom ID')
    planes = set(domain_planes(reference))
    size = volume(reference.domain)
    if section is not None:
        planes.update(_box_planes(section))
        _, size = _faces_and_volume(_domain(reference, 1, section), 1)
    key = record_digest(dict(unit='nm', planes=sorted(planes)))
    empty = _free(reference, section, reference.atoms, size)
    return tuple(
        _balance(reference, pose, section, planes, size, key, empty) for pose in poses
    )


def _balance(reference, pose, section, planes, size, key, empty):
    total = _pose_volume(pose)
    zero = F(0)
    # Exact predicates keep shared terms from widening proven zeros.
    if not size or all(_separated(a, planes) for a in pose):
        inside, outside = _exact(0), total
    elif all(_contained(a, planes) for a in pose):
        inside, outside = total, _exact(0)
    else:
        inside = (_exact(size) - _free(reference, section, pose, size)).clip(
            zero, total.upper
        )
        outside = (total - inside).clip(zero, total.upper)
    if (
        not empty.upper
        or not inside.upper
        or all(
            any(
                a.radius >= b.radius
                and _squared(a.center, b.center) <= (a.radius - b.radius) ** 2
                for a in reference.atoms
            )
            for b in pose
        )
    ):
        occupied, clash = _exact(0), inside
    elif all(
        _squared(a.center, b.center) >= (a.radius + b.radius) ** 2
        for a in reference.atoms
        for b in pose
    ):
        occupied, clash = inside, _exact(0)
    else:
        remaining = _free(reference, section, reference.atoms + pose, size)
        occupied = (empty - remaining).clip(zero, min(inside.upper, empty.upper))
        clash = (inside - occupied).clip(zero, inside.upper)
    return FixedPoseBalance(
        reference,
        pose,
        section,
        key,
        empty,
        total,
        occupied,
        clash,
        outside,
        _fraction(occupied, empty) if empty.upper else None,
        _fraction(occupied, total),
    )
