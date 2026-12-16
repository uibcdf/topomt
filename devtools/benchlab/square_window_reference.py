"""Compare analytic confinement with checked power cells in one square prism."""

import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify._interval import _exact, _sqrt
from devtools.reference_validator.verify.geometry import segment_is_free

CASE = (
    Path(__file__).resolve().parents[2]
    / 'docs/content/benchlab/synthetic/square_window_passage'
)
INPUT = '6c067c899b7b5a11e8250525d389d0572a7447d7b5a9ae28ed0ad888f5eb79da'
PROTOCOL = 'c6f58d44d078a1a1d3c6c7fbf196b424b8ef755557469c6df35713ef137835d8'
VARIANTS = (*(f'extension_{k}' for k in range(8)), 'central_gap')


def model(variant: str) -> Model:
    """Receive a layer subset with fixed corner IDs and a checked center hull."""
    raw = (CASE / 'input_v1.json').read_bytes()
    if (
        sha256(raw).hexdigest() != INPUT
        or sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL
    ):
        raise ValueError('Input coordinates or protocol changed')
    cfg = json.loads(raw)
    if variant not in cfg['layers']:
        raise ValueError('Unknown square-window variant')
    layers = cfg['layers'][variant]
    atoms = tuple(
        Atom(i, point(coords), F(cfg['atom_radius']))
        for i, *coords in cfg['sites']
        if i // 4 in layers
    )
    box = Box(atoms[0].center, atoms[-1].center)
    return Model(
        atoms, F(cfg['probe_radius']), box, INPUT, interpretation='received_binary64_nm'
    ).with_center_hull()


def _gap(source):
    heights = sorted({a.center[2] for a in source.atoms})
    gaps = list(zip(heights[:-1], heights[1:], strict=True))
    # With two omissions in different places, each open interval would
    # need its own wall endpoints and set of lateral witnesses.
    if sum(end - start != F(3, 16) for start, end in gaps) > 1:
        raise ValueError('The layer series permits only one extended gap')
    return max(gaps, key=lambda pair: pair[1] - pair[0])


def _sides(a, z):
    return {'x-': (-a, 0, z), 'x+': (a, 0, z), 'y-': (0, -a, z), 'y+': (0, a, z)}


def anchors(source: Model) -> dict:
    """Place the two axial ends and four test points in the largest gap."""
    a, _, length = source.atoms[-1].center
    mid = sum(_gap(source)) / 2
    return {
        'entry': point([0, 0, 0]),
        'exit': point([0, 0, length]),
        **{key: point(v) for key, v in _sides(a, mid).items()},
    }


def _lateral(source, a, z):
    free = {
        segment_is_free(source, point([0, 0, z]), point(p))
        for p in _sides(a, z).values()
    }
    if len(free) != 1:
        raise ValueError('Side probes disagree on a symmetric section')
    return free.pop()


def _bounds(interval):
    return [str(interval.lower), str(interval.upper)]


def profile(source: Model) -> dict:
    """Bound the closed sections along the axis and test the transition on each side."""
    a, _, length = source.atoms[-1].center
    radius = source.probe + source.atoms[0].radius
    h2 = radius**2 - a**2
    spacing = F(3, 16)
    if not spacing**2 < 4 * h2 < 4 * a**2:
        raise ValueError('Expected closed short gaps with a free axis')
    low, high = _gap(source)
    gap = high - low
    h = _sqrt(h2, 64)
    entry = exit_length = closed = _exact(length)
    openings = 2
    if gap**2 > 4 * h2:
        openings += 1 if gap > 2 * radius else 4
        entry = _exact(low) + h
        exit_length = _exact(length - high) + h
        closed = entry + exit_length
        # Use the outward brackets on both sides of the same large gap.
        for z, direction in ((low, 1), (high, -1)):
            inner = z + direction * h.lower
            outer = z + direction * (h.upper + F(1, 2**64))
            if _lateral(source, a, inner) or not _lateral(source, a, outer):
                raise ValueError(
                    'Segment clearance disagrees with the lateral threshold'
                )
    ends = anchors(source)
    if not segment_is_free(source, ends['entry'], ends['exit']):
        raise ValueError('The center axis is blocked')
    return dict(
        predicted_openings=openings,
        entry_nm=_bounds(entry),
        exit_nm=_bounds(exit_length),
        closed_nm=_bounds(closed),
        midpoint_lateral_exit=_lateral(source, a, length / 2),
    )


def reference(variant: str) -> dict:
    """Check every end and lateral opening against the analytic partition."""
    source = model(variant)
    shape = profile(source)
    physical = _measure(source, anchors(source))
    obs = physical['locations']
    count = shape['predicted_openings']
    caps = {obs[k]['opening'] for k in ('entry', 'exit')}
    sides = [v for k, v in obs.items() if k not in ('entry', 'exit')]
    outlets = {v['opening'] for v in sides if v['free']}
    if (
        physical['regions'] != 1
        or physical['openings'] != count
        or None in (caps | outlets)
        or len(caps) != 2
        or caps & outlets
        or len(outlets) != count - 2
        or any(v['free'] != (count > 2) for v in sides)
        or caps | outlets != set(next(iter(physical['incidence'].values())))
    ):
        raise ValueError(f'Unexpected checked opening partition for {variant}')
    return dict(profile=shape, physical=physical)


def survey() -> dict:
    """Rebuild the nine independent records in the frozen order."""
    return dict(
        schema='topomt.benchlab.square-window-reference/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        profiles={v: reference(v) for v in VARIANTS},
    )


if __name__ == '__main__':
    print(json.dumps(survey(), indent=2, sort_keys=True))
