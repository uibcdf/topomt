"""Measure directional area changes around a chamber with noncoplanar walls."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from devtools.benchlab import paired_apertures as paired
from devtools.benchlab import window_localization as search
from devtools.benchlab import window_transition as original
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.elbow_evaluation import changed_balls_clear_box, paths_are_free
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.nonaxial_window_selection import _interval, check_cuts
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.reference_validator.model import Box, Model, point, record_digest
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.dfnd import region_graph

PROTOCOL_PATH = original.PROTOCOL_PATH.parent / 'staggered_window_protocol.md'
PROTOCOL = 'e3f30383f83c6d016b8114b20f1ded1d4d508282312283fad60bf20a156ee741'
PREDICTION_SHA = '29e2f890dca99f90530cfe45c8f74bc7122d953d1a594309b1bafb36952f3bec'
CENTER = F(5, 4)
SHIFT = F(1, 32)
CHECKS = {
    'contracting': 'df561118d4943e223182a83a6d9b16b7a077bf405c6ff056efe7ff2098754d01',
    'reopening': '7ef7bf60ccf567b14c5e63f013d0610bf7c025b91b15550a2b7007e88686592a',
}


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


def stations(box: Box) -> dict[str, Point]:
    """Keep the three stationary cuts identical across the two arm studies."""
    return {
        'east': point((box.upper[0], 0, 0)),
        'west': point((box.lower[0], 0, 0)),
        'north': point((0, box.upper[1], 0)),
        'south': point((0, box.lower[1], 0)),
    }


def evaluate(predictions: Path, case: str, backends: tuple[str, ...]) -> dict:
    """Measure the four predeclared supports, independently of the area ranking."""
    frozen = _read(predictions, PREDICTION_SHA)
    sources, paths = arms()
    source = sources[case]
    if (
        frozen['protocol_sha256'] != PROTOCOL
        or frozen['cases'][case]['source_sha256'] != source.digest
    ):
        raise ValueError('The frozen experiment requires the same arm and protocol')
    core = paths['turned'][0]
    routes = paths_are_free(source, paths)
    chord = segment_is_free(source, core, paths['turned'][-1])
    box = original.reference_box()
    fixed = changed_balls_clear_box(sources['contracting'], sources['reopening'], box)
    if not fixed['certified'] or not all(routes.values()) or chord:
        raise ArithmeticError(
            'The chamber box or bent routes failed the geometric checks'
        )
    necks = stations(box)
    cuts = {F(1, 2), CENTER - SHIFT, CENTER, CENTER + SHIFT}
    checks = check_cuts(source, box, paths, necks, cuts, backends)
    if any('reference_volume_nm3' not in row for row in checks['candidates']):
        raise ArithmeticError('A registered section lacks checked support')
    public = [
        paired._public_extents(
            source, backend, core, necks, checks, include_sections=True
        )
        for backend in backends
    ]
    return dict(
        schema='topomt.benchlab.staggered-window.check/1',
        prediction_sha256=PREDICTION_SHA,
        case=case,
        source_sha256=source.digest,
        backends=list(backends),
        routes_free=routes,
        chord_free=chord,
        same_box=fixed,
        public_chamber=public,
        **checks,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--verify', type=Path)
    parser.add_argument('--case', choices=original.CASES)
    parser.add_argument('--rust-library', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path to preserve the frozen evidence')
    if args.verify is None:
        if args.case or args.rust_library:
            parser.error('--case and --rust-library require --verify')
        _write(args.output, predict())
    else:
        if not args.case or not args.rust_library:
            parser.error('The paired backend check requires --case and --rust-library')
        extension = _load_extension(args.rust_library)
        with patch.object(region_graph, '_load_installed_extension', lambda: extension):
            _write(args.output, evaluate(args.verify, args.case, ('python', 'rust')))
