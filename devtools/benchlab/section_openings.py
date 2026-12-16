"""Screen physical openings against a transverse plane on a strict DFN."""

from fractions import Fraction as F
from itertools import product

from devtools.benchlab.bend_section_reference import _intersections
from devtools.benchlab.opening_bands import _by_patch
from devtools.benchlab.route_escape import Station, _dot, _primitive, frame, one_turn
from devtools.reference_validator.model import Model
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.polytope import _integer_coordinates
from devtools.reference_validator.verify.power_cells import _edge_clear
from topomt._ackredit import attributed


def _level(p, n):
    if len(n) != 3 or not any(n):
        raise ValueError('Expected a nonzero section normal')
    return _dot(n, p)


def witness(parts: list[tuple], p: tuple, n: tuple) -> tuple | None:
    """Return a maximum-power point on the strict opening in the plane."""
    offset = _level(p, n)
    best: tuple[F, tuple] | None = None
    for tri, center, weight in parts:
        heights = {q: _dot(n, q) - offset for q in tri}
        # On this power triangle one ball decides clearance. The maximum
        # of its convex squared power occurs at a vertex of the cut.
        for q in _intersections(tri, ((0, 1), (1, 2), (2, 0)), heights):
            power = _squared(q, center) - weight
            if power > 0 and (best is None or (power, q) > best):
                best = power, q
    return None if best is None else best[1]


class Sections:
    """Reuse projections and optionally the actual free patches of one parent."""

    def __init__(self, model: Model, graph: dict, ids: set[int]):
        self.model = model
        self.graph = graph
        openings = [o for o in graph['openings'] if o['id'] in ids]
        if len(openings) != len(ids) or len({o['component_id'] for o in openings}) != 1:
            raise ValueError('Expected physical openings from one wet component')
        self.patches = {o['id']: o['patch_ids'] for o in openings}
        centers = {a.source_id: a.center for a in model.atoms}
        self.vertices = {
            oid: {
                centers[i]
                for pid in patches
                for i in graph['patches'][pid]['atom_indices']
            }
            for oid, patches in self.patches.items()
        }
        self.bounds: dict[tuple, dict] = {}
        self.parts: dict[int, list] = {}
        self.balls: list[tuple] = []

    def carriers(self, p: tuple, n: tuple) -> set[int]:
        """Reject openings strictly outside the plane, retaining projected ties."""
        level = _level(p, n)
        if n not in self.bounds:
            bounds = {}
            for oid, vertices in self.vertices.items():
                values = [_dot(n, q) for q in vertices]
                bounds[oid] = (min(values), max(values))
            self.bounds[n] = bounds
        return {oid for oid, (lo, hi) in self.bounds[n].items() if lo <= level <= hi}

    def points(self, p: tuple, n: tuple) -> dict[int, tuple]:
        """Locate free hull points regardless of their connectivity to the station."""
        candidates = self.carriers(p, n)
        if candidates and not self.parts:
            triangles = _by_patch(self.model, self.graph)
            self.parts = {
                oid: [t for pid in pids for t in triangles[pid]]
                for oid, pids in self.patches.items()
            }
        return {
            oid: q
            for oid in sorted(candidates)
            if (q := witness(self.parts[oid], p, n)) is not None
        }

    def slab_targets(self, p: tuple, n: tuple, half: F) -> dict[int, list[tuple]]:
        """Locate openings in a closed slab with half-offset in dot-product units.

        An opening meeting neither cap is connected, so any one of its
        patch witnesses decides presence. Keep all available witnesses for
        path tests. Presence alone gives no guarantee of access.
        """
        level = _level(p, n)
        if half < 0:
            raise ValueError('Expected a nonnegative slab offset')
        if not half:
            return {i: [('middle', q)] for i, q in self.points(p, n).items()}
        targets: dict[int, list[tuple]] = {}
        for kind, sign in [('lower', -1), ('upper', 1)]:
            shift = sign * F(half) / _dot(n, n)
            origin = tuple(x + shift * t for x, t in zip(p, n, strict=True))
            for i, q in self.points(origin, n).items():
                targets.setdefault(i, []).append((kind, q))
        for i, ids in self.patches.items():
            for j in ids:
                q = tuple(map(F, self.graph['patches'][j]['witness_nm']))
                if abs(_dot(n, q) - level) <= half:
                    targets.setdefault(i, []).append(('patch', q))
        return targets

    def connect(
        self, p: tuple, n: tuple, targets: dict[int, tuple]
    ) -> dict[int, tuple]:
        """Try the cut points and both orders of a transverse right-angle turn.

        Use only targets from points() on this model and plane. Missing paths
        remain unresolved. Strictly interior elbows avoid early hull crossings.
        """
        planes = domain_planes(self.model)

        def inside(q):
            return all(_dot(h, q) < h[3] for h in planes)

        if not inside(p):
            raise ValueError('Station must be inside the hull')
        if not self.balls:
            self.balls = [
                _integer_coordinates((*a.center, a.radius + self.model.probe))
                for a in self.model.atoms
            ]
        start = _integer_coordinates(p)
        found: dict[int, tuple] = {}
        for oid, q in targets.items():
            if _level(q, n) != _level(p, n):
                raise ValueError('Opening point outside the selected plane')
            end = _integer_coordinates(q)
            if _edge_clear(start, end, self.balls):
                found[oid] = (q,)
                continue
            delta = tuple(y - x for x, y in zip(p, q, strict=True))
            for d in frame(n):
                if _dot(d, delta) <= 0:
                    continue
                step = F(_dot(d, delta), _dot(d, d))
                elbow = tuple(a + step * b for a, b in zip(p, d, strict=True))
                mid = _integer_coordinates(elbow)
                if (
                    inside(elbow)
                    and _edge_clear(start, mid, self.balls)
                    and _edge_clear(mid, end, self.balls)
                ):
                    found[oid] = (elbow, q)
                    break
        return found


@attributed('geometry', route='benchlab', retain=False)
def paths(
    model: Model, p: tuple, n: tuple, targets: dict[int, tuple] | None = None
) -> list[tuple]:
    """Test selected targets alone or the original four axes with fallback turns."""
    at = Station(model, p)
    if targets is not None:
        hits = []
        for q in targets.values():
            d = _primitive(tuple(y - x for x, y in zip(p, q, strict=True)))
            if at.shoot(d) == q:
                hits.append(('target', q))
        return hits
    axes = frame(n)
    direct = [('axis', q) for d in axes if (q := at.shoot(d)) is not None]
    if direct:
        return direct
    return [
        ('turn', *path)
        for step, d in product(axes, repeat=2)
        if not _dot(step, d) and (path := one_turn(at, step, d)) is not None
    ]
