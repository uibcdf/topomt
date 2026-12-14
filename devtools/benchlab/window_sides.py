"""Measure signed connected-volume contrasts across supplied arm sections."""

import argparse
from collections import Counter
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

from devtools.benchlab import branch_mesh, two_offset_windows
from devtools.benchlab.chamber_anchor_sensitivity import internal_model
from devtools.benchlab.chamber_arm_reference import H, reserved_model
from devtools.benchlab.chamber_boundary_sections import DIRECTIONS, _nearby, _rectangle
from devtools.benchlab.chamber_closure_order import offset_model
from devtools.benchlab.chamber_minimum_refinement import shifted_model
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_chamber_windows import _sleeve, _span
from devtools.benchlab.multiarm_chamber import CASE, _axis_point, reserve
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.benchlab.window_shape import PROBE, matched
from devtools.reference_validator.model import Atom, Box, Model, point, record_digest
from devtools.reference_validator.verify._interval import _Interval
from devtools.reference_validator.verify.geometry import contains, point_is_free
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import ProbeAtlas

PROTOCOL = 'dabf67a7f62549956a3ad03fff6e6474d9db4e7970e177d91a774ac636f794bc'
LENGTHS = (PROBE, 3 * PROBE / 2, 2 * PROBE)


def tube() -> Model:
    """Receive the finite periodic control, with only the axial line vacant."""
    sites = [
        (i * H, j * H, k * H)
        for i, j, k in product(range(5), range(-1, 2), range(-1, 2))
        if j or k
    ]
    atoms = tuple(Atom(n, point(p), H / 2) for n, p in enumerate(sites))
    return Model(atoms, PROBE, Box(point((0, -H, -H)), point((4 * H, H, H))), PROTOCOL)


def transfer() -> Model:
    """Move the single asymmetric radius edit to the window of the extended model."""
    m = matched()['both']
    (site,) = [a for a in m.atoms if a.center == (2 * H, -H, 0)]
    if site.radius != H / 2:
        raise ValueError('Unexpected parent radius at the transfer site')
    atoms = tuple(
        replace(a, radius=Fraction(17, 128)) if a == site else a for a in m.atoms
    )
    return replace(m, atoms=atoms, source_sha256=PROTOCOL)


def contrast(inner: _Interval, outer: _Interval) -> _Interval:
    """Bound (I-O)/(I+O) using its opposite monotonicities for positive volumes."""
    if min(inner.lower, outer.lower) <= 0:
        raise ValueError('Both connected volumes must be positive')

    def ratio(i, o):
        return (i - o) / (i + o)

    return _Interval(ratio(inner.lower, outer.upper), ratio(inner.upper, outer.lower))


def choose(
    stations: list[Fraction], scores: list[_Interval | None]
) -> tuple[str, list[str], str | None]:
    """Retain possible maxima and choose only a strictly dominant positive one."""
    if (
        not stations
        or len(stations) != len(scores)
        or len(set(stations)) != len(stations)
    ):
        raise ValueError('Require distinct sections paired with their scores')
    if None in scores:
        return 'missing', list(map(str, stations)), None
    available = [s for s in scores if s is not None]
    best = max(s.lower for s in available)
    possible = [
        str(x) for x, s in zip(stations, available, strict=True) if s.upper >= best
    ]
    if max(s.upper for s in available) <= 0:
        return 'nonpositive', possible, None
    if best <= 0:
        return 'uncertain', possible, None
    if len(possible) != 1:
        return 'overlap', possible, None
    return 'selected', possible, possible[0]


def side(
    source: Model,
    axis: int,
    direction: int,
    length: Fraction,
    witness: Point,
    cache: dict,
) -> dict:
    """Reuse only identical local boxes, atoms, radii, probe and face witness."""
    start = witness[axis]
    box = _sleeve(axis, start, start + direction * length)
    if direction not in (-1, 1) or not all(
        contains(source.domain, p) for p in box.vertices
    ):
        raise ValueError('Require a complete directed box within the hull')

    def local(p):
        return point(
            (direction * (p[axis] - start), *(p[i] for i in range(3) if i != axis))
        )

    # Reflections and axis permutations preserve volumes. Keep the inverse
    # source map for every use of a checked local model, including mesh edits.
    sites = sorted(
        (local(a.center), a.radius, a.source_id)
        for a in _nearby(source, box.vertices, source.probe)
    )
    atoms = tuple(Atom(i, p, r) for i, (p, r, _) in enumerate(sites))
    domain = _sleeve(0, Fraction(), length)
    canonical = Model(atoms, source.probe, domain, PROTOCOL)
    anchor = local(witness)
    key = (canonical, anchor)
    if key not in cache:
        result = _span(canonical, domain, anchor)
        if not result['witness_fits'] or result['volume_nm3'] is None:
            raise ArithmeticError('The independent checker rejected the shared patch')
        cache[key] = dict(**result, model_sha256=canonical.digest)
    return dict(**cache[key], source_ids=[i for _, _, i in sites])


def _measure_plane(source, atlas, axis, sign, distance, length, cache):
    x = sign * distance
    row: dict = dict(distance_nm=str(distance))
    boxes = [_sleeve(axis, x, x + s * length) for s in (-1, 1)]
    if distance < length or not all(
        contains(source.domain, p) for b in boxes for p in b.vertices
    ):
        return dict(**row, reason='outside'), None
    corners = _rectangle(axis, x, H / 2, H / 2)
    support = atlas.polygon([tuple(v * atlas.scale for v in p) for p in corners])
    row['patch_count'] = len(support.pieces)
    if len(support.pieces) != 1:
        return dict(**row, reason='patch_count'), None
    witness = _axis_point(axis, x)
    if not point_is_free(source, witness):
        (key,) = support.pieces
        witness = point(list(map(Fraction, atlas.witnesses_nm(key))))
    row['witness_nm'] = list(map(str, witness))
    volumes = []
    for name, direction in [('inner', -sign), ('outer', sign)]:
        value = side(source, axis, direction, length, witness, cache)
        row[name] = value
        volumes.append(_Interval(*map(Fraction, value['volume_nm3'])))
    bound = contrast(*volumes)
    row['contrast'] = [str(bound.lower), str(bound.upper)]
    return row, bound


def profile(
    source: Model, arm: str, stations: list[Fraction], length: Fraction, cache: dict
) -> dict:
    """Compare equal lengths oriented from the center toward a named mouth."""
    if source.probe != PROBE or not isinstance(source.domain, Box) or length <= 0:
        raise ValueError('Expected the registered sphere, a box and positive length')
    axis, sign = DIRECTIONS[arm]
    atlas = ProbeAtlas(
        [a.center for a in source.atoms], [a.radius for a in source.atoms], source.probe
    )
    rows, scores = [], []
    for distance in stations:
        row, score = _measure_plane(source, atlas, axis, sign, distance, length, cache)
        rows.append(row)
        scores.append(score)
    status, possible, selected = choose(stations, scores)
    return dict(planes=rows, status=status, possible_nm=possible, selected_nm=selected)


def _models():
    for name, source in matched().items():
        yield name, source, ('east',)
    yield 'wide', reserve(), ('east', 'north')
    for name in ('original', *branch_mesh.spec()['single_insertions']):
        yield name, branch_mesh.models(name)[0], ('east', 'north')
    yield 'displaced', offset_model(), ('east',)
    yield 'offset_pair', two_offset_windows.model(float(PROBE)), ('east', 'west')
    yield 'internal', internal_model(), ('east',)
    yield 'shifted', shifted_model(H), ('east',)
    for name in ('taper', 'short'):
        yield name, reserved_model(name), ('east',)
    yield 'tube', tube(), ('east',)
    yield 'transfer', transfer(), ('east',)


def stations(source: Model, arm: str) -> list[Fraction]:
    """Use internal atomic layers, excluding the registered buried mesh edits."""
    axis, sign = DIRECTIONS[arm]
    if not isinstance(source.domain, Box):
        raise ValueError('Expected the study box')
    end = source.domain.upper[axis] if sign > 0 else -source.domain.lower[axis]
    # All registered layers have at least four wall atoms. A buried
    # single-site insertion must not introduce an extra candidate.
    counts = Counter(sign * a.center[axis] for a in source.atoms)
    return sorted(v for v, n in counts.items() if 0 < v < end and n >= 4)


@attributed('geometry', route='benchlab', retain=False)
def predict() -> dict:
    """Freeze the paired volumes and decisions before comparison with labels."""
    if sha256((CASE / 'window_sides_protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Window side protocol changed')
    cases = {}
    cache: dict = {}
    for name, source, arms in _models():
        measured = {}
        for arm in arms:
            positions = stations(source, arm)
            measured[arm] = {
                str(length): profile(source, arm, positions, length, cache)
                for length in LENGTHS
            }
        cases[name] = dict(model_sha256=source.digest, arms=measured)
    return dict(
        schema='topomt.benchlab.window-sides/1',
        protocol_sha256=PROTOCOL,
        probe_nm=str(PROBE),
        primary_nm=str(2 * PROBE),
        cases=cases,
        distinct_local_checks=len(cache),
        scientific_sha256=record_digest(cases),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, predict())
