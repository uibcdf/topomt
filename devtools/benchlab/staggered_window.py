"""Measure directional area changes around a chamber with noncoplanar walls."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import window_localization as search
from devtools.benchlab import window_transition as original
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.nonaxial_window_selection import _interval
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.reference_validator.model import Model, point, record_digest

PROTOCOL_PATH = original.PROTOCOL_PATH.parent / 'staggered_window_protocol.md'
PROTOCOL = 'e3f30383f83c6d016b8114b20f1ded1d4d508282312283fad60bf20a156ee741'
PREDICTION_SHA = '29e2f890dca99f90530cfe45c8f74bc7122d953d1a594309b1bafb36952f3bec'
CENTER = F(5, 4)
SHIFT = F(1, 32)


def _stagger(model: Model) -> Model:
    atoms = []
    for atom in model.atoms:
        x, y, z = atom.center
        if x == CENTER and y * y + z * z == F(1, 16):
            x += -SHIFT if y else SHIFT
            atom = replace(atom, center=point((x, y, z)))
        atoms.append(atom)
    return replace(
        model,
        atoms=tuple(atoms),
        source_sha256=record_digest(dict(parent=model.digest, protocol=PROTOCOL)),
    )


def arms() -> tuple[dict[str, Model], dict[str, list[Point]]]:
    """Move the two opposing atom pairs without changing the four center paths."""
    if sha256(PROTOCOL_PATH.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed two-plane protocol')
    models, paths = original.holdouts()
    return {name: _stagger(model) for name, model in models.items()}, paths


def contraction(profile: list[dict], index: int) -> str:
    """Test a decrease across three consecutive bracket minima in path order."""
    if not 0 < index < len(profile) - 1:
        return 'unresolved'
    rows = profile[index - 1 : index + 2]
    brackets = [_interval(row['bracket_nm']) for row in rows]
    if brackets[0][1] != brackets[1][0] or brackets[1][1] != brackets[2][0]:
        raise ValueError('Expected consecutive search intervals')
    for row, (left, right) in zip(rows, brackets, strict=True):
        # Boundary minima can be the same section viewed from two brackets.
        spans = [_interval(span) for span in row['possible_nm']]
        if not spans or not all(left < a <= b < right for a, b in spans):
            return 'unresolved'
    before, here, after = [_interval(row['area_nm2']) for row in rows]
    return original._require(
        original._smaller(here, before), original._smaller(after, here)
    )


def _profile(source: Model, end: F, phase: F) -> list[dict]:
    rows = search.locate_arm(source, end, phase)
    return [dict(row, contraction=contraction(rows, i)) for i, row in enumerate(rows)]


def predict() -> dict:
    """Save the interval evidence before reading the proposed section positions."""
    sources, paths = arms()
    start, bend = paths['turned'][:2]
    return dict(
        schema='topomt.benchlab.staggered-window/1',
        protocol_sha256=PROTOCOL,
        direction_nm=[list(map(str, p)) for p in (start, bend)],
        section_side_nm=str(2 * search.HALF),
        cases={
            name: dict(
                source_sha256=source.digest,
                probe_nm=str(source.probe),
                phases={str(f): _profile(source, bend[0], f) for f in search.PHASES},
            )
            for name, source in sources.items()
        },
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path to preserve the frozen evidence')
    _write(args.output, predict())
