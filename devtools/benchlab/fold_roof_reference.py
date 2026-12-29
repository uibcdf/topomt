"""Exact fit and escape certificates on a retained line and a covered station."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab import partly_covered_groove as roof
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.catalog_topology import PDBS, read_reference
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.shape_escape_reference import OBSERVATIONS, ROOT, R
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import _squared, contains

PROTOCOL = '78ed54f95066c6df9f44e9840cb14e455f0a45ac8dfaad06951743dde33300a4'
TRANSFERS = '1e0bdc6f2dadd31440ace20c2ca6d71961ecab58baa4df59b1d8dc8eb25290fd'
FOLD_RADII = (F(1.1 / 10), F(0.158), F(0.159), F(0.16))
ROOF_RADII = (F(0.14), F(0.144), F(0.152))


def models() -> dict[str, Model]:
    """Reconstruct the exact corner and both trenches from the received inputs."""
    data = read_reference('edge_cavity')
    (cut,) = [c for c in data['profiles'] if c['probe_angstroms'] == 1.1]
    opened, covered = roof.fixture()
    return dict(
        folded_corner=catalog_hull_model(PDBS['edge_cavity'], data, cut),
        covered_groove=replace(covered, probe=ROOF_RADII[0]),
        open_groove=replace(opened, probe=ROOF_RADII[0]),
    )


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def _sub(a, b):
    return point([x - y for x, y in zip(a, b, strict=True)])


def _step(a, v, t=F(1)):
    return point([x + t * y for x, y in zip(a, v, strict=True)])


def _limit(model, path):
    d2 = min(
        _squared(atom.center, _closest(atom.center, a, b))
        for a, b in pairwise(path)
        for atom in model.atoms
    )
    return dict(limit2=str(d2), path_nm=[list(map(str, p)) for p in path])


def _anchor(model, path):
    if any(not contains(model.domain, p) for p in path):
        raise ArithmeticError('Escape leaves the finite domain')
    if not any(_dot(p[:3], path[-1]) == p[3] for p in domain_planes(model)):
        raise ArithmeticError('Escape does not end on the hull')
    distances = {a.source_id: _squared(a.center, path[0]) for a in model.atoms}
    fit2 = min(distances.values())
    escape = _limit(model, path)
    if F(escape['limit2']) != fit2:
        raise ArithmeticError('Route provides only a lower bound on escape')
    return dict(
        point_nm=escape['path_nm'][0],
        atoms=sorted(i for i, d in distances.items() if d == fit2),
        fit2=str(fit2),
        escape2=escape['limit2'],
        exit_nm=escape['path_nm'],
    )


def certify_span(model: Model, a: tuple, b: tuple, shift: tuple) -> list[dict]:
    """Prove that each translated segment attains its starting fit limit."""
    v = _sub(b, a)
    if _dot(v, shift) != 0:
        raise ValueError('The normal must be perpendicular to the course')
    if a == b or not _dot(shift, shift) or {atom.radius for atom in model.atoms} != {R}:
        raise ValueError(
            'Expected a nontrivial span, a translation and equal atom radii'
        )
    # Subtract the common quadratic. Each atom now supplies an affine line.
    rows = []
    for atom in model.atoms:
        d = _squared(atom.center, a)
        rows.append((d, _squared(atom.center, b) - d, atom.source_id, atom.center))
    t = F(0)
    result = []
    while t < 1:
        # At an exact switch take the smallest right derivative.
        _, s, i, c = min((d + t * slope, slope, i, c) for d, slope, i, c in rows)
        start = _squared(c, a)
        end = min(
            [F(1)] + [(d - start) / (s - slope) for d, slope, _, _ in rows if slope < s]
        )
        if end <= t:
            raise ArithmeticError('Non-increasing nearest-site partition')
        left, right = _step(a, v, t), _step(a, v, end)
        # Projection onto shift is constant on the course for every atom.
        # The squared exit-distance minus this owner's fit distance is affine.
        for p in (left, right):
            if _anchor(model, [p, _step(p, shift)])['fit2'] != str(_squared(p, c)):
                raise ArithmeticError('Site partition misses an active obstacle')
        foot = _closest(c, left, right)
        result.append(
            dict(
                owner=i,
                lower=str(t),
                upper=str(end),
                minimum_nm=list(map(str, foot)),
                minimum2=str(_squared(c, foot)),
            )
        )
        t = end
    return result


def _fold(model, course):
    a, b = course[0], course[-1]
    v = _sub(b, a)
    ts = [_dot(_sub(p, a), v) / _dot(v, v) for p in course]
    if ts != sorted(set(ts)) or [_step(a, v, t) for t in ts] != course:
        raise ValueError('The retained course is not one oriented segment')
    center = point(
        [sum(xs) / len(xs) for xs in zip(*model.domain.vertices, strict=True)]
    )
    ends = [_step(center, _sub(p, center), F(32, 31)) for p in (a, b)]
    (plane,) = [
        z for z in domain_planes(model) if all(_dot(z[:3], p) == z[3] for p in ends)
    ]
    n = plane[:3]
    shift = _step((0, 0, 0), n, (plane[3] - _dot(n, a)) / _dot(n, n))
    spans = certify_span(model, a, b, shift)
    _, middle, right = spans
    x, y = (_step(a, v, F(row['lower'])) for row in (middle, right))
    dip = point(list(map(F, middle['minimum_nm'])))
    if dip in (x, y):
        raise ArithmeticError('Missing internal minimum between two switches')
    points = {f'saved-{i}': p for i, p in enumerate(course)}
    points.update(left=x, dip=dip, right=y)
    anchors = {k: _anchor(model, [p, _step(p, shift)]) for k, p in points.items()}
    # Each piece is convex quadratic. Its endpoints and minimum split it
    # into monotone intervals, including contacts at isolated thresholds.
    sequence = [F(anchors['saved-0']['fit2'])]
    for row in spans:
        p = _step(a, v, F(row['upper']))
        sequence.extend(
            [F(row['minimum2']), min(_squared(p, h.center) for h in model.atoms)]
        )
    counts = []
    for r in FOLD_RADII:
        free = [False] + [d > (R + r) ** 2 for d in sequence]
        counts.append(sum(not u and w for u, w in pairwise(free)))
    bypass = [x, _step(x, shift, F(1, 2)), _step(y, shift, F(1, 2)), y]
    if any(_dot(z[:3], p) >= z[3] for p in bypass for z in domain_planes(model)):
        raise ArithmeticError('A bypass vertex reaches the exterior')
    return dict(
        anchors=anchors,
        spans=spans,
        interval_counts=counts,
        chord=_limit(model, [x, y]),
        bypass=_limit(model, bypass),
        radii_nm=list(map(str, FOLD_RADII)),
        normal_shift_nm=list(map(str, shift)),
    )


def screen(model: Model, station: tuple) -> dict:
    """Block every straight exit by a complete column at the last roof ridge."""
    if not isinstance(model.domain, Box):
        raise ValueError('The paired trenches require a rectangular domain')
    x, y, _ = roof._grids(model)
    column = max(u for u in x if u < roof.RIGHT)
    top = model.domain.upper[2]
    if not station[0] < column < roof.RIGHT or not contains(model.domain, station):
        raise ValueError('Expected an interior station behind the screen')
    # The shallowest possible rising ray ends at the far edge of the top.
    z = station[2] + (top - station[2]) * (column - station[0]) / (x[-1] - station[0])
    margin = roof._face_margin(model, (y, [top]), 0, column, ((y[0], y[-1]), (z, top)))
    if margin <= 0:
        raise ValueError('Column cannot certify blockage for every direction')
    return dict(x_nm=str(column), minimum_z_nm=str(z), margin2=str(margin))


def _binding(source, model, scope):
    return dict(
        model_sha256=model.digest,
        scope=scope,
        **{k: source[k] for k in ('parent', 'mouth', 'opening', 'result_key')},
    )


def reference() -> dict:
    """Check saved support identity and certify the predicted local escape paths."""
    if (
        sha256((ROOT / 'fold_and_roof_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Changed fold and roof protocol')
    saved = _read(ROOT / 'parent_shape_observations_v1.json.gz', OBSERVATIONS)
    transfer = _read(ROOT / 'folded_course_transfer_v1.json.gz', TRANSFERS)
    parents = {c['case']: c for c in saved['cases']}
    source = models()
    (corner,) = [c for c in transfer['corner'] if c['planes'] == 3]
    (layer,) = [r for r in corner['transfers'] if r['fraction'] == '1/32']
    course = layer['longest_public_route']['path_nm']
    matched = {
        r['case']: r for r in transfer['grooves'] if F(r['probe_nm']) == ROOF_RADII[0]
    }
    (layer,) = [r for r in matched['covered']['transfers'] if r['scale'] == '1/32']
    detour = layer['exit']['detour_nm']
    for name, record, key, route, scope in (
        (
            'folded_corner',
            corner,
            'retained_course',
            course,
            'transverse_width_unresolved',
        ),
        (
            'covered_groove',
            matched['covered'],
            'detour',
            detour,
            'point_measurement_only',
        ),
    ):
        parent = parents[name]
        (observation,) = parent['observations']
        if (
            parent['routes'][key]['route_nm'] != route
            or parent['parent_support']['context']['result_key'] != record['result_key']
            or observation['reasons'] != [scope]
            or observation['shape'] is not None
            or F(record['probe_nm']) != source[name].probe
        ):
            raise ValueError('Different parent, local support or observed scope')
    folded = source['folded_corner']
    result = {
        'folded_corner': dict(
            **_binding(corner, folded, 'transverse_width_unresolved'),
            **_fold(folded, [point(list(map(F, p))) for p in course]),
        )
    }
    path = [point(list(map(F, p))) for p in detour]
    p = path[0]
    # This earlier control covers the five other faces and the top as far
    # as RIGHT at 1.2 angstroms. The same cover holds at the larger probe.
    cover = roof.strip_reference(*roof.fixture())
    for case in ('covered', 'open'):
        name = case + '_groove'
        m = source[name]
        if not isinstance(m.domain, Box) or {a.radius for a in m.atoms} != {R}:
            raise ValueError('Unexpected trench domain or atom radius')
        if m.probe < roof.PROBES[0] or m.probe != F(matched[case]['probe_nm']):
            raise ValueError('The original face cover or capture no longer applies')
        vertical = [p, point((*p[:2], m.domain.upper[2]))]
        result[name] = dict(
            **_binding(matched[case], m, 'point_measurement_only'),
            anchors=dict(station=_anchor(m, path if case == 'covered' else vertical)),
            radii_nm=list(map(str, ROOF_RADII)),
            vertical=_limit(m, vertical),
        )
    result['covered_groove']['screen'] = dict(
        **screen(source['covered_groove'], p),
        **{
            k: cover[k]
            for k in ('wall_margin_nm2', 'roof_margin_nm2', 'left_roof_stop_nm')
        },
    )
    return dict(
        schema='topomt.benchlab.fold-roof-reference/1',
        cases=result,
        sources=dict(protocol=PROTOCOL, parents=OBSERVATIONS, transfers=TRANSFERS),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, reference())
