"""Common reach proofs for the native and BenchLab volume integrators.

The integrators supply their own endpoint arithmetic and intersections.
Each owner set refers only to the selected parents of one pose.
"""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from typing import Any

from .beach import _distance2
from .probe_regions import dot, sub


@dataclass
class _Piece:
    known: dict[tuple[str, ...], F]
    hits: dict[str, Any]
    union_lower: F
    shared_upper: F

    @classmethod
    def empty(cls, owners, zero):
        return cls(defaultdict(F), dict.fromkeys(owners, zero), F(0), F(0))

    def add(self, other):
        """Add measures on disjoint pieces."""
        for key, value in other.known.items():
            self.known[key] += value
        for owner, hit in other.hits.items():
            self.hits[owner] += hit
        self.union_lower += other.union_lower
        self.shared_upper += other.shared_upper

    def tighten(self, other):
        """Intersect proofs for the same piece obtained with different cuts."""
        for key, value in other.known.items():
            self.known[key] = max(self.known.get(key, F(0)), value)
        for owner, hit in other.hits.items():
            self.hits[owner] = self.hits[owner].clip(hit.lower, hit.upper)
        self.union_lower = max(self.union_lower, other.union_lower)
        self.shared_upper = min(self.shared_upper, other.shared_upper)


def _certified(total, hits):
    """Lower bounds on disjoint owner sets from marginal volume bounds."""
    # To guarantee a set K, subtract the largest possible missed volume
    # for each member and the largest hit for each nonmember. A positive
    # bound requires every member's lower bound to exceed every outsider's
    # upper bound. Only prefixes in descending lower-bound order can pass.
    excluded = sum((v.upper for v in hits.values()), F(0))
    proved = {(): total.lower - excluded} if total.lower > excluded else {}
    members = []
    overlap = total.upper
    for fid in sorted(hits, key=lambda key: -hits[key].lower):
        members.append(fid)
        overlap -= total.upper - hits[fid].lower
        if overlap <= 0:
            break
        excluded -= hits[fid].upper
        if overlap > excluded:
            proved[tuple(sorted(members))] = overlap - excluded
    return proved


def _radii(ball, probe, grid, candidates):
    """Sandwich a local sweep by concentric balls about one trial point."""
    q = tuple(v * grid for v in ball.center)
    t = ball.radius * grid
    stack = list(candidates)
    trials = set()
    hull = set()
    while stack:
        cloud = stack.pop()
        trials.update(cloud.inner)
        if cloud.children:
            stack.extend(cloud.children)
        else:
            hull.update(cloud.outer)
    w = min(trials, key=lambda x: (_distance2(q, x), x))
    v = sub(q, w)

    # For y in the pose and source z, |y-w|² - |y-z|² <= 2(y-w)·(z-w).
    # Maximize the dot product over the pose box and the outer hull,
    # allowing one lost grid step per coordinate of every source vertex.
    def support(z):
        d = sub(z, w)
        return dot(v, d) + t * sum(map(abs, d))

    error = sum(map(abs, v)) + 3 * t
    maximum = max(F(0), max(map(support, hull)) + error)
    # Retain the original BenchLab 128-bit outward witness radius.
    square = probe**2 + 2 * maximum / grid**2
    scale = 1 << 128
    root = isqrt((square.numerator * scale**2) // square.denominator)
    upper = F(
        root + (root**2 * square.denominator < square.numerator * scale**2), scale
    )
    lower = max(F(0), probe - F(2, grid))
    return tuple(F(x, grid) for x in w), lower, upper


def _disjoint_caps(ball, trials, *, misses):
    """Prove pairwise disjoint hit or miss directions over the entire ball."""
    t = ball.radius
    caps = []
    for w, lo, hi in trials:
        v = sub(w, ball.center)
        d2 = dot(v, v)
        excess = lo**2 - d2 if misses else d2 - hi**2
        # At radial distance s the necessary projection along v (hits)
        # or -v (misses) is (excess +/- s²)/(2s). Under this condition
        # its minimum on (0,t] is at t and is nonnegative.
        if excess < t * t:
            return False
        height = (excess - t * t if misses else excess + t * t) / (2 * t)
        perpendicular2 = d2 - height**2
        if perpendicular2 < 0:
            return False
        caps.append((v, height, perpendicular2))
    for (v, h, a), (w, k, b) in combinations(caps, 2):
        # A common unit direction would imply v·w >= h*k - sqrt(a*b).
        # Reversing both axes for misses preserves their dot product.
        gap = h * k - dot(v, w)
        if gap <= 0 or gap**2 <= a * b:
            return False
    return True


def _tighten_caps(proof, ball, total, trials):
    """Report whether disjoint directions determine the classes from marginals."""
    if len(trials) < 2 or any(
        v.upper and k not in trials for k, v in proof.hits.items()
    ):
        return False
    if _disjoint_caps(ball, trials.values(), misses=False):
        proof.union_lower = sum((v.lower for v in proof.hits.values()), F(0))
        proof.shared_upper = F(0)
        for i in trials:
            if proof.hits[i].lower:
                proof.known[(i,)] = proof.hits[i].lower
    elif _disjoint_caps(ball, trials.values(), misses=True):
        # Every point missed by i is reached by all the other owners.
        # The all-owner lower bound is already supplied by _certified.
        proof.union_lower = total.lower
        for i in trials:
            missed = total.lower - proof.hits[i].upper
            if missed > 0:
                group = tuple(sorted(trials.keys() - {i}))
                proof.known[group] = max(proof.known.get(group, F(0)), missed)
    else:
        return False
    return True


def _joint_minima(total, hits, trials, intersection):
    """Prove disjoint classes from intersections of the inner witness balls."""
    if not 2 <= len(trials) <= 3:
        return {}
    # Each variable owner has a known inner ball and an upper bound on
    # its true swept volume. Anything added to an inner intersection
    # must belong to at least one of these marginal remainders.
    joint: dict[frozenset[str], tuple[F, F]] = {frozenset(): (total.lower, total.upper)}
    for i in trials:
        joint[frozenset((i,))] = hits[i].lower, hits[i].upper
    for n in range(2, len(trials) + 1):
        for members in combinations(trials, n):
            part = intersection(members)
            gap = sum((hits[i].upper - hits[i].lower for i in members), F(0))
            cap = min(hits[i].upper for i in members)
            upper = min(cap, part.upper + gap)
            if part.lower > upper:
                raise ArithmeticError('Joint pose intersection exceeds a marginal')
            joint[frozenset(members)] = part.lower, upper

    # The remaining owners are either absent or cover the piece within
    # the stated bounds. Charge every possible miss of a full owner.
    fixed = {i for i, v in hits.items() if i not in trials and v.upper}
    lost = sum((total.upper - hits[i].lower for i in fixed), F(0))
    lower = {}
    for group in joint:
        # Inclusion-exclusion gives the volume hit by exactly this group.
        amount = -lost
        for superset, (lo, hi) in joint.items():
            if group <= superset:
                amount += -hi if (len(superset) - len(group)) % 2 else lo
        if amount > 0:
            lower[tuple(sorted(group | fixed))] = amount
    return lower


def _prove(ball, total, hits, trials, intersection, *, use_caps=True):
    """Combine marginal, disjoint-direction and joint proofs on one cell."""
    # Every shared point occurs in a group other than the largest, even
    # with three or more parents. Preserve a proved zero through summation.
    upper = [v.upper for v in hits.values()]
    proved = _Piece(
        _certified(total, hits),
        hits,
        max(v.lower for v in hits.values()),
        min(total.upper, sum(upper, F(0)) - max(upper)),
    )
    disjoint = use_caps and _tighten_caps(proved, ball, total, trials)
    if intersection is not None and not disjoint:
        joint = _joint_minima(total, hits, trials, intersection)
        for key, lower in joint.items():
            proved.known[key] = max(proved.known.get(key, F(0)), lower)
    return proved
