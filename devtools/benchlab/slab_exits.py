"""Restrict the strict DFND power cells without treating cut faces as exits."""

from collections.abc import Callable
from fractions import Fraction as F
from itertools import chain

from devtools.benchlab.junction_profiles import _clipped_power_cells
from devtools.benchlab.probe_access_volumes import _clip, _domain
from devtools.benchlab.transverse_exits import section
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.geometry import point_is_free
from devtools.reference_validator.verify.polytope import _evaluate
from topomt.dfnd.core._homogeneous import clear_between_free_ends, power_numerator
from topomt.dfnd.core.probe_regions import Partition, ProbeAtlas, dot, sub


def _plane(n, offset):
    return tuple(offset.denominator * v for v in n), offset.numerator


def _radial(corners, center, x):
    direction = sub(x, center)
    return max(corners, key=lambda v: F(dot(direction, v), v[3]))


def _record(witnesses, stations, exits, artificial):
    parts = [
        dict(point_nm=list(map(str, p)), openings=sorted(ids))
        for p, ids in zip(witnesses, exits, strict=True)
    ]
    return dict(
        parts=parts,
        stations=stations,
        artificial=artificial,
        reachable={k: parts[i]['openings'] for k, i in stations.items()},
    )


class SlabExits:
    """Reuse exact power cells across widths, locating outlets on the original hull."""

    def __init__(self, model: Model, opening_at: Callable | None = None):
        self.model = model
        self.opening_at = opening_at
        self.atlas = atlas = ProbeAtlas(
            [a.center for a in model.atoms],
            [a.radius for a in model.atoms],
            model.probe,
        )
        self.planes = domain_planes(model)
        self.boundary = {}
        self.cells = {}
        for i, faces in _clipped_power_cells(atlas, _domain(model, atlas.scale, None)):
            corners = set(chain.from_iterable(faces))
            # Squared distance to the owner is convex on its power cell.
            if not any(
                power_numerator(v, atlas.xyz[i], atlas.weights[i]) > 0 for v in corners
            ):
                continue
            self.cells[i] = faces
            for j, h in enumerate(self.planes):
                face = [v for v in corners if dot(h, v) == h[3] * atlas.scale * v[3]]
                if face:
                    self.boundary[i, j] = face
        self.ids: dict[tuple, int] = {}

    def _nm(self, v):
        return point([F(c, v[3] * self.atlas.scale) for c in v[:3]])

    def _outlet(self, i, v):
        if self.opening_at is None:
            raise ValueError('Expected an opening locator')
        # Identity may be transferred along a free segment on an original
        # hull face. This segment never supplies a connection in the slab.
        for j, h in enumerate(self.planes):
            if dot(h, v) == h[3] * self.atlas.scale * v[3]:
                q = _radial(
                    self.boundary[i, j],
                    self.atlas.xyz[i],
                    tuple(F(x, v[3]) for x in v[:3]),
                )
                if q not in self.ids:
                    self.ids[q] = self.opening_at(self._nm(q))
                return self.ids[q]
        return None

    def _planar(self, stations, n):
        if self.opening_at is None:
            raise ValueError('Expected an opening locator')
        row = section(self.model, stations, n)
        exits: list[set[int]] = [set() for _ in row['pieces']]
        for w in row['boundary']:
            exits[w['piece']].add(self.opening_at(point(list(map(F, w['point_nm'])))))
        return _record(row['pieces'], row['stations'], exits, 0)

    def cut(self, stations: dict, n: tuple, width: F) -> dict:
        """Measure each station in the slab of absolute dot product at most width."""
        if self.opening_at is None:
            raise ValueError('Expected an opening locator')
        if (
            not stations
            or not any(n)
            or width < 0
            or len(n) != 3
            or not all(type(x) is int for x in n)
        ):
            raise ValueError(
                'Expected stations, nonzero integer normal and nonnegative offset'
            )
        origin = dot(next(iter(stations.values())), n)
        for p in stations.values():
            if (
                dot(n, p) != origin
                or not point_is_free(self.model, p)
                or any(_evaluate(h, p) >= 0 for h in self.planes)
            ):
                raise ValueError('Stations must be interior, free and coplanar')
        if width == 0:
            return self._planar(stations, n)
        atlas = self.atlas
        cuts = [
            _plane(tuple(sign * x for x in n), (F(width) + sign * origin) * atlas.scale)
            for sign in (-1, 1)
        ]
        return self._spatial(stations, cuts, outlets=True)

    def above(self, stations: dict, floor: F) -> dict:
        """Group free anchors on the upper hull in the slab z >= floor (nm)."""
        top = max(p[2] for p in self.model.domain.vertices)
        if floor >= top or not stations:
            raise ValueError('Expected anchors and a floor below the top')
        if any(
            p[2] != top or not point_is_free(self.model, p) for p in stations.values()
        ):
            raise ValueError('Expected free anchors on the top')
        cuts = [_plane((0, 0, -1), -F(floor) * self.atlas.scale)]
        return self._spatial(stations, cuts, outlets=False)

    def _spatial(self, stations, cuts, *, outlets):
        atlas = self.atlas
        groups = Partition()
        free: dict[tuple, int] = {}
        hull = {}
        caps = set()
        cells = {}
        for i, faces in self.cells.items():
            rings = _clip(faces, cuts)
            if not rings:
                continue
            center = atlas.xyz[i]
            cells[i] = set(chain.from_iterable(rings))
            for v in cells[i]:
                if v in free:
                    continue
                power = power_numerator(v, center, atlas.weights[i])
                if power <= 0:
                    continue
                free[v] = power
                groups.parent[v] = v
                if not outlets:
                    continue
                opening = self._outlet(i, v)
                if opening is not None:
                    hull[v] = opening
                elif any(dot(axis, v) == b * v[3] for axis, b in cuts):
                    caps.add(v)
            for ring in rings:
                for a, b in zip(ring[-1:] + ring[:-1], ring, strict=True):
                    if (
                        a in free
                        and b in free
                        and groups.root(a) != groups.root(b)
                        and clear_between_free_ends(a, b, center, free[a])
                    ):
                        groups.join(a, b)
        parts = sorted(groups.groups(), key=min)
        index = {v: j for j, part in enumerate(parts) for v in part}
        labels = {}
        for key, p in stations.items():
            x = tuple(a * atlas.scale for a in p)
            owner = min(atlas.sites, key=lambda i: atlas.power(x, i))
            labels[key] = index[_radial(cells[owner], atlas.xyz[owner], x)]
        if not outlets:
            return labels
        exits = [{hull[v] for v in part if v in hull} for part in parts]
        return _record(
            [self._nm(min(part)) for part in parts], labels, exits, len(caps)
        )
