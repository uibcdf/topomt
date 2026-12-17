"""Bound the first passage between two anchors as a horizontal slab grows."""

from fractions import Fraction as F

from devtools.benchlab.slab_exits import SlabExits
from devtools.reference_validator.model import Model, point, scalar
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify.geometry import contains, point_is_free
from topomt.dfnd.core.probe_regions import ProbeAtlas, along


def _atlas(model):
    return ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )


def _rectangle(bounds, axis, level, scale):
    first, second = (i for i in range(3) if i != axis)
    corners = []
    for a, b in ((0, 0), (1, 0), (1, 1), (0, 1)):
        p = list(bounds.lower)
        p[axis] = level
        if a:
            p[first] = bounds.upper[first]
        if b:
            p[second] = bounds.upper[second]
        corners.append(tuple(x * scale for x in p))
    return tuple(corners)


def _face(model, bounds, atlas):
    corners = _rectangle(bounds, 2, bounds.upper[2], 1)
    if not all(contains(model.domain, p) for p in corners):
        raise ValueError('Expected a complete rectangular top face')
    return atlas.polygon(tuple(tuple(x * atlas.scale for x in p) for p in corners))


def _top_anchors(atlas, face):
    """Select the highest minimum power vertex in each free top piece."""
    best: dict[tuple, tuple] = {}
    for i, vertices in face.cells.items():
        for v in vertices:
            if v in face.labels:
                key = face.labels[v]
                score = (-atlas.power(v, i), v)
                if key not in best or score < best[key]:
                    best[key] = score
    if len(best) != len(face.pieces):
        raise ArithmeticError('Missing free vertex on the top face')
    return tuple(sorted(point([x / atlas.scale for x in v]) for _, v in best.values()))


class _Barrier:
    """Check full coverage of one vertical separator above any floor."""

    @staticmethod
    def midplane(a: tuple, b: tuple) -> tuple[int, F]:
        """Identify the same separator across multiple pairs."""
        axis = max((0, 1), key=lambda i: abs(a[i] - b[i]))
        return axis, (a[axis] + b[axis]) / 2

    def __init__(self, atlas, bounds, a, b):
        self.scale = atlas.scale
        self.atlas = atlas
        self.axis, self.level = self.midplane(a, b)
        plane = atlas.polygon(_rectangle(bounds, self.axis, self.level, atlas.scale))
        self.highest_free = max((v[2] for v in plane.labels), default=None)
        # Squared distance is convex on an owner's polygon. A clipped
        # polygon can have a free point only if some vertex is free.
        # Test original free vertices and the intersections of the floor
        # with chords from a free endpoint. This includes every possible
        # new free vertex, even when the stored corners are unordered.
        self.chords = [
            (i, v, w)
            for i, vertices in plane.cells.items()
            for v in vertices
            if v in plane.labels
            for w in vertices
            if v[2] < w[2]
        ]

    def covered(self, floor):
        z = floor * self.scale
        if self.highest_free is not None and self.highest_free >= z:
            return False
        for i, v, w in self.chords:
            if v[2] < z < w[2]:
                p = along(v, w, (z - v[2]) / (w[2] - v[2]))
                if self.atlas.power(p, i) > 0:
                    return False
        return True


class _Path:
    """Cache horizontal squared distances for the three proposed legs."""

    def __init__(self, model, a, b):
        self.a, self.b = a, b
        self.domain = model.domain
        self.vertical = []
        self.crossing = []
        dx, dy = b[0] - a[0], b[1] - a[1]
        span = dx * dx + dy * dy
        for atom in model.atoms:
            x, y, z = atom.center
            r2 = (atom.radius + model.probe) ** 2
            for p in (a, b):
                budget = r2 - (x - p[0]) ** 2 - (y - p[1]) ** 2
                if budget >= 0:
                    self.vertical.append((z, budget))
            t = max(F(0), min(F(1), ((x - a[0]) * dx + (y - a[1]) * dy) / span))
            budget = r2 - (x - a[0] - t * dx) ** 2 - (y - a[1] - t * dy) ** 2
            if budget >= 0:
                self.crossing.append((z, budget))

    def points(self, floor):
        return self.a, (*self.a[:2], floor), (*self.b[:2], floor), self.b

    def clear(self, floor):
        # Every center lies at or below the top for the U. Clamping
        # also admits external centers when testing a restricted box.
        top = self.a[2]
        if any((max(floor, min(z, top)) - z) ** 2 <= r2 for z, r2 in self.vertical):
            return False
        if any((floor - z) ** 2 <= r2 for z, r2 in self.crossing):
            return False
        return all(contains(self.domain, p) for p in self.points(floor)[1:3])


class FaceJoin:
    """Bracket the highest traversable floor for two separate top pieces.

    Parameters
    ----------
    model
        Convex domain with a rectangular upper face. Units are nm.
    a, b
        Strictly free anchors on different pieces of that face. Omit
        both to select a maximum power vertex per piece on a two-piece face.

    Raises
    ------
    ValueError
        The top face or anchors do not meet the stated conditions.
    """

    def __init__(self, model: Model, a: tuple | None = None, b: tuple | None = None):
        self.model = model
        bounds = bounding_box(model)
        self.bottom, self.top = bounds.lower[2], bounds.upper[2]
        atlas = _atlas(model)
        face = _face(model, bounds, atlas)
        if a is None and b is None:
            if len(face.pieces) != 2:
                raise ValueError('Expected exactly two free pieces on the top face')
            a, b = _top_anchors(atlas, face)
        elif a is None or b is None:
            raise ValueError('Supply both anchors or neither')
        self.a, self.b = a, b = point(a), point(b)
        if a[2] != self.top or b[2] != self.top:
            raise ValueError('Both anchors must lie on the top face')
        if not point_is_free(model, a) or not point_is_free(model, b):
            raise ValueError('Both anchors must be strictly free')
        if len({face.locate(tuple(x * atlas.scale for x in p)) for p in (a, b)}) != 2:
            raise ValueError('Expected distinct free pieces of the top face')
        self.path = _Path(model, a, b)
        self.barrier = _Barrier(atlas, bounds, a, b)
        self._slab: SlabExits | None = None

    def spatial(self, floor: F) -> bool:
        """Check the complete slab, allowing detours at any retained height."""
        floor = scalar(floor)
        if not self.bottom <= floor < self.top:
            raise ValueError('Expected a floor below the top inside the height range')
        if self._slab is None:
            self._slab = SlabExits(self.model)
        labels = self._slab.above({'a': self.a, 'b': self.b}, floor)
        return labels['a'] == labels['b']

    def decide(self, floor: F) -> tuple[bool, str]:
        """Check for a free path or a full barrier before clipping in 3D."""
        floor = scalar(floor)
        if not self.bottom <= floor <= self.top:
            raise ValueError('Unexpected floor height')
        if floor == self.top:
            return False, 'face'
        if self.path.clear(floor):
            return True, 'path'
        if self.barrier.covered(floor):
            return False, 'barrier'
        return self.spatial(floor), 'slab'

    def search(self, width: F, *, max_steps: int = 48) -> dict:
        """Return connected and separate floor bounds in nm and decision history."""
        width = scalar(width)
        if width <= 0 or type(max_steps) is not int or max_steps < 0:
            raise ValueError('Expected positive width and a nonnegative step budget')
        lo, hi = self.bottom, self.top
        trials = []

        def test(level):
            connected, method = self.decide(level)
            trials.append(dict(floor_nm=str(level), connected=connected, method=method))
            return connected

        test(hi)
        for _ in range(max_steps):
            if hi - lo <= width:
                break
            mid = (lo + hi) / 2
            if test(mid):
                lo = mid
            else:
                hi = mid
        # Until the first positive proof, lo is just a search limit.
        # A path found higher is also valid in the complete domain.
        if lo == self.bottom and not test(lo):
            raise ValueError('The two anchors are disconnected in the complete domain')
        return dict(
            status='resolved' if hi - lo <= width else 'unresolved',
            connected_nm=str(lo),
            separate_nm=str(hi),
            axis=self.barrier.axis,
            level_nm=str(self.barrier.level),
            trials=trials,
        )
