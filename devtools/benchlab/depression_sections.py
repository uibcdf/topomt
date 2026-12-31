"""Certify axis sections of large catalogue inputs without enumerating the hull."""

import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from scipy.spatial import ConvexHull, QhullError

from devtools.benchlab.catalog_reference import uniform_pdb_model
from devtools.benchlab.synthetic_inventory import CATALOG
from devtools.benchlab.synthetic_profiles import RECORD, _xyz
from devtools.benchlab.wall_rays import along, check_event, first_event
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw

CASES = (
    'surface_funnel',
    'surface_cleft',
    'pathological_pocket_in_pocket',
    'surface_groove',
)
Point = tuple[F, F, F]
DOWN = point((0, 0, -1))


def models(path: Path, digest: str) -> tuple[Model, Model]:
    """Represent the ordered PDB in exact decimal and received binary64 nm."""
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError('PDB digest differs from the source profile')
    rows = [s for s in raw.decode('ascii').splitlines() if s.startswith('HETATM')]
    if not rows or any(s[76:78].strip().upper() != 'AR' for s in rows):
        raise ValueError('Expected an all-argon catalogue input')
    atoms = tuple(
        Atom(i, point(tuple(x / 10 for x in _xyz(row))), F('0.188'))
        for i, row in enumerate(rows)
    )
    axes = tuple(zip(*(a.center for a in atoms), strict=True))
    box = Box(point(tuple(map(min, axes))), point(tuple(map(max, axes))))
    decimal = Model(atoms, F('0.14'), box, digest)

    def nm(value):
        return F(puw.get_value(puw.quantity(value, 'angstroms'), to_unit='nm'))

    return decimal, uniform_pdb_model(path, digest, nm(1.88), nm(1.4))


def _support(centers, triangle, origin, axis):
    # Project a candidate onto the transverse coordinate plane. Exact
    # nonnegative barycentric weights prove the point belongs to the hull.
    i, j = (axis + 1) % 3, (axis + 2) % 3
    a, b, c = (centers[k] for k in triangle)

    def area(u, v):
        return (u[i] - a[i]) * (v[j] - a[j]) - (u[j] - a[j]) * (v[i] - a[i])

    det = area(b, c)
    if not det:
        return None
    beta, gamma = area(origin, c) / det, area(b, origin) / det
    if min(beta, gamma, 1 - beta - gamma) < 0:
        return None
    db, dc = b[axis] - a[axis], c[axis] - a[axis]
    # The affine plane must bound *all* input atoms. A wrong proposal
    # from Qhull can only prevent certification.
    slope_i = (db * (c[j] - a[j]) - dc * (b[j] - a[j])) / det
    slope_j = (dc * (b[i] - a[i]) - db * (c[i] - a[i])) / det
    positive = negative = False
    for p in centers:
        h = p[axis] - a[axis] - slope_i * (p[i] - a[i]) - slope_j * (p[j] - a[j])
        positive |= h > 0
        negative |= h < 0
        if positive and negative:
            return None
    if not (positive or negative):
        return None
    return int(negative), a[axis] + beta * db + gamma * dc


class Sections:
    """Recover exact closed hull intervals on specified axis lines only."""

    def __init__(self, model: Model):
        self.model = model
        self.centers = [atom.center for atom in model.atoms]
        if not isinstance(model.domain, Box) or any(
            not lo <= x <= hi
            for p in self.centers
            for x, lo, hi in zip(p, model.domain.lower, model.domain.upper, strict=True)
        ):
            raise ValueError('A box enclosing every source atom is required')
        self.box = model.domain
        self.triangles = None
        if not set(self.box.vertices) <= set(self.centers):
            try:
                self.triangles = ConvexHull(self.centers).simplices
            except QhullError as error:
                raise ValueError('Missing full-dimensional hull proposal') from error

    def ends(self, origin: Point, axis: int) -> tuple[F, F]:
        """Bound the entire line by two supported convex combinations."""
        if self.triangles is None:
            if any(
                k != axis and not self.box.lower[k] <= x <= self.box.upper[k]
                for k, x in enumerate(origin)
            ):
                raise ValueError('Line misses the box')
            return self.box.lower[axis], self.box.upper[axis]
        found = {}
        for triangle in self.triangles:
            candidate = _support(self.centers, triangle, origin, axis)
            if candidate is not None:
                side, position = candidate
                found[side] = position
            if len(found) == 2 and found[0] < found[1]:
                return found[0], found[1]
        raise ValueError('Could not certify a positive hull interval')

    def event(self, origin: Point, axis: int, stop: F) -> dict:
        """Clip an all-atom first contact to a proven hull endpoint."""
        direction = point(
            [int(k == axis) * (1 if stop > origin[axis] else -1) for k in range(3)]
        )
        limit = abs(stop - origin[axis])
        result = first_event(self.model, origin, direction, limit)
        if result['kind'] != 'excluded':
            check_event(self.model, origin, direction, result, limit=limit, bits=64)
        if result['kind'] == 'range':
            # In the displaced input the certified hull ends before the box.
            result['kind'] = 'hull'
        return result

    def width(self, p: Point, axis: int) -> dict:
        """Preserve ties and free exits on both sides of a connected span."""
        lo, hi = self.ends(p, axis)
        if not lo < p[axis] < hi:
            raise ValueError('Expected an interior section')
        ends = [self.event(p, axis, q) for q in (lo, hi)]
        if any(e['kind'] == 'excluded' for e in ends):
            raise ArithmeticError('Section origin has no free neighborhood')
        width = [str(sum(F(e['distance_nm'][i]) for e in ends)) for i in (0, 1)]
        kind = 'paired' if all(e['kind'] == 'wall' for e in ends) else 'open'
        return dict(kind=kind, width_nm=width, ends=ends)


def measure(model: Model) -> dict:
    """Follow the central free interval from the roof and enclose six spans."""
    hull = Sections(model)
    bottom, top = hull.ends(point((0, 0, 0)), 2)
    roof = point((0, 0, top))
    entry = hull.event(roof, 2, bottom)
    samples: list[dict] = []
    if entry['kind'] != 'excluded':
        depth = F(entry['distance_nm'][0])
        if depth <= 0:
            raise ArithmeticError('No positive certified depth')
        for quarter in (1, 2, 3):
            p = along(roof, DOWN, depth * quarter / 4)
            if not segment_is_free(model, roof, p):
                raise ArithmeticError('An axial segment meets a sphere')
            samples.append(
                dict(
                    quarter=quarter,
                    point_nm=list(map(str, p)),
                    x=hull.width(p, 0),
                    y=hull.width(p, 1),
                )
            )
    reversals = {}
    for axis, name in enumerate('xy'):
        for row in samples:
            if row[name]['kind'] != 'paired':
                continue
            p = point(list(map(F, row['point_nm'])))
            # A contact above this station suggests a wider cut below.
            # Require a second certified span, even on a spherical wall.
            hits = {i for e in row[name]['ends'] for i in e['atoms']}
            if not any(a.center[2] > p[2] for a in model.atoms if a.source_id in hits):
                continue
            q = along(p, DOWN, depth / 32)
            span = hull.width(q, axis)
            if span['kind'] == 'paired' and F(span['width_nm'][0]) > F(
                row[name]['width_nm'][1]
            ):
                if not segment_is_free(model, p, q):
                    raise ArithmeticError('Widening requires a connected path')
                reversals[name] = dict(
                    quarter=row['quarter'], point_nm=list(map(str, q)), span=span
                )
                break
    return dict(
        box_model_sha256=model.digest,
        hull_witness='box_corners'
        if hull.triangles is None
        else 'supporting_triangles',
        roof_nm=list(map(str, roof)),
        bottom_nm=str(bottom),
        entry=entry,
        slices=samples,
        reversals=reversals,
    )


def compare(decimal: dict, received: dict) -> None:
    """Reject changed events, first-contact identities and width order."""

    def key(r):
        def event(e):
            return e['kind'], e['atoms']

        def order(axis):
            spans = [tuple(map(F, x[axis]['width_nm'])) for x in r['slices']]
            return [(a[1] < b[0], a[0] > b[1]) for a, b in zip(spans, spans[1:])]

        return (
            event(r['entry']),
            [[event(e) for axis in 'xy' for e in x[axis]['ends']] for x in r['slices']],
            {
                axis: (row['quarter'], [event(e) for e in row['span']['ends']])
                for axis, row in r['reversals'].items()
            },
            order('x'),
            order('y'),
        )

    if key(decimal) != key(received):
        raise ArithmeticError(
            'First contact or width order differs between the numerical models'
        )


def source_models(case: str) -> tuple[Model, Model]:
    """Bind the reference to the catalogue before reading DFND results."""
    if case not in CASES:
        raise ValueError('Unknown control')
    source = json.loads(RECORD.read_text())['sources'][case]
    if source['probe_A'] != 1.4:
        raise ValueError('Expected the reserved 1.4 Å probe')
    return models(CATALOG / f'{case}.pdb', source['sha256'])
