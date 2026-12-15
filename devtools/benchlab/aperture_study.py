"""Replay connected cuts of the four-ring models and the registered bend."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path
from time import process_time

from devtools.benchlab import centering_study as study
from devtools.benchlab import section_moments
from devtools.benchlab.aperture import Sections, _root
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.reference_validator.model import point
from devtools.reference_validator.verify._interval import _exact, _outward, _sqrt
from devtools.reference_validator.verify.edge_volume import _angle
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import dot, sub

CASE = study.tube.CASE
PROTOCOL = '0cc7245d6c98199d350fa620b5644a2af9c65255c0fbd9523ccbb753e0f53e26'
BEND = '425444c32c2ecf4b07d52ddc56b60295b76c1a4064814fed8bb9e4b77e7b8c1c'
HALF = F(3, 8)


def _pair(x, limit=F(1, 10**9)):
    value = _outward(x, 160)
    if value.upper - value.lower > limit:
        raise ArithmeticError('Unresolved aperture measurement')
    return [str(value.lower), str(value.upper)]


def _record(cut):
    parts = []
    for p in cut.parts:
        parts.append(
            dict(
                witness_nm=list(map(str, p.witness)),
                area_nm2=_pair(p.area, F(1, 10**12)),
                centroid_nm=list(map(_pair, p.centroid)),
                centroid_state=p.centroid_state,
                widths_nm=list(map(_pair, p.widths)),
                equivalent_nm=_pair(p.equivalent),
            )
        )
    return dict(
        position_nm=list(map(str, cut.p)),
        normal=list(map(int, cut.n)),
        selected=cut.selected,
        disk_nm=None if cut.disk is None else _pair(cut.disk),
        parts=parts,
    )


def _overlap(*bounds):
    if max(b.lower for b in bounds) > min(b.upper for b in bounds):
        raise ArithmeticError('Section measurements disagree')


@lru_cache(maxsize=128)
def reference(r2: F) -> dict | None:
    """Check a fourfold aperture using the corner sector and box moments."""
    a = HALF
    if r2 >= 2 * a * a:
        return None
    if r2 < a * a:
        raise ValueError('The four disks must reach the side midpoints')
    h = _sqrt(r2 - a * a, 256)
    span = _exact(a) - h
    angle = _angle(span / (_exact(a) + h), 256)
    area = _exact(4) * (_exact(a) * span - _exact(r2) * angle)
    disk = _sqrt(2 * a * a, 256) - _sqrt(r2, 256)
    # All free points lie in this tight square, even at the last open probe.
    b = span.upper
    raw, _ = section_moments.integrate(
        (-b, b, -b, b),
        tuple((x, y, r2) for x, y in product((-a, a), repeat=2)),
        depth=9,
    )
    _overlap(area, raw[0])
    for index in (1, 2, 5):
        _overlap(raw[index], _exact(0))
    _overlap(raw[3], raw[4])
    return dict(area=area, disk=disk, box_width=_exact(4) * _root(raw[3] / raw[0]))


def _check_square(model, cut):
    x = cut.p[0]
    disks = {(y, z): F(0) for y, z in product((-HALF, HALF), repeat=2)}
    for atom in model.atoms[:16]:
        u, y, z = atom.center
        disks[y, z] = max(disks[y, z], (atom.radius + model.probe) ** 2 - (x - u) ** 2)
    (r2,) = set(disks.values())
    ref = reference(r2)
    if ref is None:
        if cut.parts or cut.selected is not None:
            raise ArithmeticError('Expected a covered plane')
        return dict(r2_nm2=str(r2))
    (part,) = cut.parts
    if cut.selected != 0 or part.centroid_state != 'inside' or part.area.lower <= 0:
        raise ArithmeticError('Missing open central section')
    _overlap(part.area, ref['area'])
    _overlap(cut.disk, ref['disk'])
    _overlap(*part.widths, ref['box_width'])
    for a, b in zip(part.centroid, cut.p):
        _overlap(a, _exact(b))
    return dict(
        r2_nm2=str(r2),
        area_nm2=_pair(ref['area']),
        disk_nm=_pair(ref['disk']),
        box_width_nm=_pair(ref['box_width'], F(1, 10)),
    )


def sample(path: list, count: int) -> list[dict]:
    """Make stations at equal arc increments with verified positioning error."""
    if count < 1 or len(path) < 2:
        raise ValueError('Expected a path and a positive sample count')
    lengths = [_sqrt(_squared(a, b), 192) for a, b in zip(path, path[1:])]
    if any(v.lower <= 0 for v in lengths):
        raise ValueError('Degenerate route edge')
    arc = [_exact(0)]
    for length in lengths:
        arc.append(arc[-1] + length)
    stations = []
    segment = 0
    for i in range(count + 1):
        target = arc[-1] * _exact(F(i, count))
        while segment + 1 < len(lengths) and arc[segment + 1].upper < target.lower:
            segment += 1
        fraction = (target - arc[segment]) / lengths[segment]
        t = fraction.lower
        if fraction.upper != t:
            t = F(round(t * (1 << 44)), 1 << 44)
        t = max(F(0), min(t, F(1)))
        pos = point([x + t * (y - x) for x, y in zip(path[segment], path[segment + 1])])
        achieved = arc[segment] + _exact(t) * lengths[segment]
        error = achieved - target
        if max(abs(error.lower), abs(error.upper)) > F(1, 10**12):
            raise ArithmeticError('Station missed target arc length')
        stations.append(
            dict(parameter=segment + t, position=pos, arc_nm=_pair(achieved))
        )
    return stations


def normal(stations: list, index: int, span: int) -> tuple:
    """Use a sign-canonical rounded secant with an explicit half-span."""
    a, b = (
        stations[max(0, index - span)],
        stations[min(index + span, len(stations) - 1)],
    )
    n, _, _ = study.center._frame(sub(b['position'], a['position']))
    factor = gcd(*n)
    return tuple(x // factor for x in n)


def intersections(cut, path: list) -> list[dict]:
    """Retain all plane crossings by path parameter, including coplanar spans."""
    heights = [dot(cut.n, sub(v, cut.p)) for v in path]
    hits = []
    for i, h in enumerate(heights):
        if h == 0:
            hits.append((F(i), path[i], i + 1 < len(path) and heights[i + 1] == 0))
        elif i + 1 < len(path) and h * heights[i + 1] < 0:
            t = h / (h - heights[i + 1])
            p = point([a + t * (b - a) for a, b in zip(path[i], path[i + 1])])
            hits.append((i + t, p, False))
    result = []
    for parameter, p, span in hits:
        k = cut.locate(p)
        if k is None:
            raise ValueError('Blocked plane crossing on proposed route')
        result.append(dict(parameter=str(parameter), patch=k, coplanar_next=span))
    return result


def _straight(name, model, states):
    if len(model.atoms) == 20:
        study.tube.ref.central_cell(model)
    results = {}
    for label, state in states.items():
        current = replace(model, probe=F(state['probe_nm']))
        saved = state['meshes'][str(len(model.atoms))]
        if current.digest != saved['model_sha256']:
            raise ValueError('Changed straight model')
        stations = sample(study._path(state['metrics']), 24)
        solver = Sections(current)
        rows = []
        for i in range(25) if label == 'start' else (8,):
            p = stations[i]['position']
            n = normal(stations, i, 2)
            if normal(stations, i, 4) != n or n != (1, 0, 0):
                raise ArithmeticError('Different axial direction')
            cut = solver.cut(p, n)
            ref = _check_square(current, cut)
            if (cut.selected is None) != (label == 'upper'):
                raise ArithmeticError('Section disagrees with the known plane state')
            rows.append(
                dict(i=i, arc_nm=stations[i]['arc_nm'], reference=ref, **_record(cut))
            )
        results[label] = dict(
            probe_nm=str(current.probe),
            model_sha256=current.digest,
            key=saved['key'],
            sections=rows,
        )
        print(
            name,
            len(model.atoms),
            label,
            len(rows),
            round(process_time(), 2),
            flush=True,
        )
    return results


def _straight_pair(name, states):
    pair = {
        str(len(model.atoms)): _straight(name, model, states)
        for model in (study.tube.parent.fixture(name), study.tube.ref.fixture(name))
    }
    for label in states:
        for a, b in zip(
            pair['16'][label]['sections'], pair['20'][label]['sections'], strict=True
        ):
            if a['selected'] != b['selected'] or a['reference'] != b['reference']:
                raise ArithmeticError('Different section after adding buried sites')
            if a['selected'] is not None:
                for field in (
                    'disk_nm',
                    'area_nm2',
                    'equivalent_nm',
                    'widths_nm',
                    'centroid_nm',
                ):
                    x, y = (
                        m[field] if field == 'disk_nm' else m['parts'][0][field]
                        for m in (a, b)
                    )
                    if isinstance(x[0], str):
                        x, y = [x], [y]
                    for u, v in zip(x, y, strict=True):
                        _overlap(study.tube._interval(u), study.tube._interval(v))
    return pair


def _bend():
    saved = _read(CASE / 'interior_bound_v1.json.gz', BEND)
    model = study.bend_model()
    path = study._path(saved['metrics'])
    if (
        saved['model_sha256'] != model.digest
        or len(path) != 45
        or not all(segment_is_free(model, a, b) for a, b in zip(path, path[1:]))
    ):
        raise ValueError('Invalid bend input')
    stations = sample(path, 16)
    solver = Sections(model)
    rows = []
    for span in (1, 2):
        for i in range(1, 16):
            station = stations[i]
            n = normal(stations, i, span)
            cut = solver.cut(station['position'], n)
            record = _record(cut)
            if cut.selected is None:
                raise ArithmeticError('Missing path section')
            hits = intersections(cut, path)
            if not any(
                h['patch'] == cut.selected and F(h['parameter']) == station['parameter']
                for h in hits
            ):
                raise ArithmeticError('Station missing from its own plane')
            if i == 8:
                reverse = _record(solver.cut(cut.p, tuple(-x for x in n)))
                if dict(reverse, normal=record['normal']) != record:
                    raise ArithmeticError('Section changed on reversal')
            rows.append(
                dict(
                    i=i,
                    span=span,
                    arc_nm=station['arc_nm'],
                    parameter=str(station['parameter']),
                    hits=hits,
                    **record,
                )
            )
            print(
                span, i, len(cut.parts), len(hits), round(process_time(), 2), flush=True
            )
    return dict(
        model_sha256=model.digest,
        probe_nm=str(model.probe),
        key=saved['key'],
        sections=rows,
    )


@attributed('geometry', route='benchlab')
def replay(case: str) -> dict:
    """Measure the registered straight family or the held curved route."""
    if sha256((CASE / 'aperture_protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed section protocol')
    sources = study.sources()
    if case == 'straight':
        rows = {
            name: _straight_pair(name, states)
            for name, states in sources['straight'].items()
        }
    elif case == 'bend':
        rows = _bend()
    else:
        raise ValueError('Unknown aperture study')
    return dict(
        schema='topomt.benchlab.apertures/1',
        case=case,
        protocol_sha256=PROTOCOL,
        parent_sha256=study.PARENT if case == 'straight' else BEND,
        results=rows,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=('straight', 'bend'))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, replay(args.case))
