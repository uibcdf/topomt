"""Exclude interior clearance maxima on a uniform atomic-center hull."""

from collections import Counter
from itertools import product
from math import lcm

from devtools.reference_validator.model import HullDomain, Model
from devtools.reference_validator.verify.polytope import _cross, _dot
from topomt._ackredit import attributed

# Axes, diagonals and 2:1 slopes between a floor and an end wall.
# Both orientations are checked by comparing the two projection bounds.
_DIRECTIONS = sorted(
    (
        d
        for d in product(range(-2, 3), repeat=3)
        if d > (0, 0, 0) and 1 in map(abs, d) and sum(map(abs, d)) <= 3
    ),
    key=lambda d: sum(map(abs, d)),
)


def _separated(box, sites):
    # Even weak separation suffices. For x in the box and a nearest site a,
    # (x-a).d >= 0 implies |x+t*d-a|^2 > |x-a|^2 for every t > 0.
    for a, b, c in _DIRECTIONS:
        low = high = 0
        for (lo, hi), sign in zip(box, (a, b, c), strict=True):
            low += min(lo * sign, hi * sign)
            high += max(lo * sign, hi * sign)
        projections = [a * x + b * y + c * z for x, y, z in sites]
        if max(projections) <= low or min(projections) >= high:
            return True
    return False


def _bounds(box, sites):
    # At any point in this box its nearest squared distance is at most
    # the smallest of the individual site upper bounds. Preserve all ties.
    lower = []
    upper = []
    for site in sites:
        near = far = 0
        for (lo, hi), x in zip(box, site, strict=True):
            near += max(lo - x, x - hi, 0) ** 2
            far += max(hi - x, x - lo) ** 2
        lower.append((near, site))
        upper.append(far)
    limit = min(upper)
    return limit, [p for d, p in lower if d <= limit]


@attributed('geometry', route='benchlab')
def escape_cover(model: Model, *, levels: int = 14, budget: int = 100_000) -> dict:
    """Test for absence of trapped components at every probe >= model.probe.

    A component away from the hull boundary attains its maximum clearance
    in the interior. Its nearest centers must surround the maximizer in
    three dimensions. Work on a superset of the hull with exact integers.

    Parameters
    ----------
    model
        Fixed hull, uniform atomic radius and lower probe in nm.
    levels, budget
        Maximum octree depth and total number of boxes, including the root.

    Returns
    -------
    dict
        Counts by proof rule. Unresolved boxes give no trapping verdict.
        A complete cover says nothing about whether any probe fits.

    Raises
    ------
    ValueError
        The geometry or work limits lie outside the study.
    """
    if not isinstance(model.domain, HullDomain):
        raise ValueError('Expected the atomic-center hull')
    return _cover(model, levels, budget)


@attributed('geometry', route='benchlab')
def center_escape_cover(
    model: Model,
    *,
    levels: int = 14,
    budget: int = 100_000,
    residual: set[tuple[int, ...]] | None = None,
) -> dict:
    """Exclude trapping on the convex hull of a full-dimensional center set.

    The octree covers the bounding box of *every* site. A trapped component
    of the strict free set in the center hull would have a clearance maximum
    in its three-dimensional interior. This necessary condition can be
    excluded without enumerating the boundary facets. No claim is made for
    the supplied model domain, arbitrary subdomains or component counts.
    Optionally collect candidate site indices on the remaining boxes.
    """
    direction = normal = None
    for atom in model.atoms:
        v = tuple(
            x - y for x, y in zip(atom.center, model.atoms[0].center, strict=True)
        )
        if direction is None:
            if any(v):
                direction = v
        elif normal is None:
            candidate = _cross(direction, v)
            if any(candidate):
                normal = candidate
        elif _dot(v, normal):
            return _cover(model, levels, budget, residual)
    raise ValueError('Expected full-dimensional centers')


def _cover(model: Model, levels: int, budget: int, residual=None) -> dict:
    if len({a.radius for a in model.atoms}) != 1:
        raise ValueError('The cover requires uniform atomic radii')
    if not 0 <= levels <= 14 or not 1 <= budget <= 100_000:
        raise ValueError('Invalid depth or box budget')

    expanded = model.atoms[0].radius + model.probe
    # Reserve exact midpoint bits for every possible subdivision.
    scale = (
        lcm(
            expanded.denominator,
            *(x.denominator for a in model.atoms for x in a.center),
        )
        << levels
    )
    radius2 = int(expanded * scale) ** 2
    centers = [tuple(int(x * scale) for x in a.center) for a in model.atoms]
    indices = {p: i for i, p in enumerate(centers)} if residual is not None else {}
    root = tuple((min(axis), max(axis)) for axis in zip(*centers, strict=True))
    pending = [(root, centers, 0)]
    counts: Counter[str] = Counter()
    boxes = 1
    deepest = 0
    while pending:
        box, candidates, depth = pending.pop()
        deepest = max(deepest, depth)
        upper, sites = _bounds(box, candidates)
        if upper <= radius2:
            counts['covered'] += 1
        elif len(sites) < 4:
            counts['too_few_sites'] += 1
        elif _separated(box, sites):
            counts['separated'] += 1
        elif depth == levels or boxes + 8 > budget:
            counts['unresolved'] += 1
            if residual is not None:
                residual.add(tuple(sorted({indices[s] for s in sites})))
        else:
            halves = [((a, (a + b) // 2), ((a + b) // 2, b)) for a, b in box]
            pending.extend((child, sites, depth + 1) for child in product(*halves))
            boxes += 8

    return dict(
        status='unresolved' if counts['unresolved'] else 'no_trapping',
        boxes=boxes,
        depth=deepest,
        covered=counts['covered'],
        too_few_sites=counts['too_few_sites'],
        separated=counts['separated'],
        unresolved=counts['unresolved'],
    )
