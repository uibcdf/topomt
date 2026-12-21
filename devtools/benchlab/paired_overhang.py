"""Check a tied pair of separators along one finite DFN route."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path
from typing import Literal

from devtools.benchlab import displaced_separator as displaced
from devtools.benchlab import oblique_separator as separator
from devtools.benchlab import overhang_pass as overhang
from devtools.benchlab import raised_wall_pass as raised
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.oblique_anchor_transfer import _check
from devtools.benchlab.surface_pass import _read
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.dfnd.core.probe_regions import ProbeAtlas

INPUT = '8c575e8a9196db6d7f0709a40aa92e1c212afe4be97077a09c34c7122ccfe970'
PROTOCOL = '468067efb601fd1648c091883d62ec37b3f6417d519edf999ce368d824b5a60d'
REFERENCE = '16dbc3fae251399804488caaa8dde959a70178d947a0b4fecf16a25c0b6fb054'
COPY_ID_SHIFT = 18


def fixture() -> tuple[Model, dict, tuple[F, F, F], tuple[F, F]]:
    """Build the twin columns and extend the original center hull."""
    base, cfg, _, column_x = displaced.fixture()
    raw = json.loads(_read('paired_overhang_input_v1.json', INPUT))
    _read('paired_overhang_protocol.md', PROTOCOL)
    if base.source_sha256 != raw['base_input_sha256'] or not isinstance(
        base.domain, Box
    ):
        raise ValueError('The twin columns require the frozen displaced wall')
    half = F(raw['outer_half_width_nm'])
    west, east = map(F, raw['column_offsets_nm'])
    a, b, c = map(F, raw['witnesses_x_nm'])
    lo, hi = base.domain.lower, base.domain.upper
    outer = {lo[0]: -half, hi[0]: half}
    domain = Box(point((-half, *lo[1:])), point((half, *hi[1:])))
    boundary = [
        replace(site, center=point((outer[site.center[0]], *site.center[1:])))
        for site in base.atoms
        if site.center[0] in outer
    ]
    columns = [
        replace(
            site, source_id=site.source_id + shift, center=point((x, *site.center[1:]))
        )
        for x, shift in ((west, 0), (east, COPY_ID_SHIFT))
        for site in base.atoms
        if site.center[0] == column_x
    ]
    atoms = tuple(sorted(boundary + columns, key=lambda site: site.source_id))
    if not set(domain.vertices) <= {site.center for site in atoms}:
        raise ArithmeticError('The box must be the center hull')
    return Model(atoms, base.probe, domain, INPUT), cfg, (a, b, c), (west, east)


def _column_transitions(model: Model, x: F, shift: int) -> list[list[str]]:
    intersects = {
        site.source_id
        for site in model.atoms
        if abs(site.center[0] - x) <= site.radius + model.probe
    }
    if intersects != {i + shift for i in (5, 6, 7, 17)}:
        raise ArithmeticError('Other spheres intersect the separator plane')
    return [
        displaced._circle_height(model, (a + shift, b + shift), upper=upper)
        for a, b, upper in ((6, 7, True), (6, 17, False), (5, 6, True))
    ]


def _transitions(model: Model, offsets: tuple[F, F]) -> list[list[str]]:
    west, east = offsets
    rows = [
        _column_transitions(model, west, 0),
        _column_transitions(model, east, COPY_ID_SHIFT),
    ]
    if rows[0] != rows[1]:
        raise ArithmeticError('The two columns do not have coincident transitions')
    return rows[0]


def _pairs(xs: tuple[F, F, F]) -> dict[str, separator.Anchors]:
    a, b, c = xs
    return {
        'west_east': separator._on_midline((a, c)),
        'west_center': separator._on_midline((a, b)),
        'center_east': separator._on_midline((b, c)),
    }


def reference() -> dict:
    """Check both plane schedules and the three independent witness queries."""
    model, cfg, xs, offsets = fixture()
    low, high = cfg['window_nm']
    if not all(
        segment_is_free(model, point((x, 0, low)), point((x, 0, high))) for x in xs
    ):
        raise ArithmeticError('A registered witness leaves strict free space')
    transitions = _transitions(model, offsets)
    pairs = _pairs(xs)
    width = cfg['slab_half_width_nm']
    heights = cfg['reference_heights_nm']
    slabs = [
        _check(overhang._span(model, z - width, z + width), pairs, z) for z in heights
    ]
    cap = _check(overhang._span(model, F(0), heights[2]), pairs, heights[2])
    if not all(cap['connected'].values()) or any(
        tuple(row['connected'][name] for row in slabs) != overhang.REGISTERED_STATES
        for name in pairs
    ):
        raise ArithmeticError(
            'The independent witness connectivity differs from the protocol'
        )
    return dict(
        model_sha256=model.digest,
        protocol_sha256=PROTOCOL,
        planes=[separator._plane_record((1, 0, x)) for x in offsets],
        transition_heights_nm=transitions,
        slabs=slabs,
        capped_at_closure=cap,
    )


def read_reference() -> dict:
    """Read the frozen independent paired-column observations."""
    return json.loads(
        gzip.decompress(_read('paired_overhang_reference_v1.json.gz', REFERENCE))
    )


def observe(ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Test ambiguous selection and measure how the three witnesses connect."""
    model, cfg, xs, _ = fixture()
    if (ref['model_sha256'], ref['protocol_sha256']) != (model.digest, PROTOCOL):
        raise ValueError('The reference is for a different paired-column study')
    search = separator.select(
        model, separator._on_midline((xs[0], xs[2])), cfg['window_nm'], backend=backend
    )
    if (
        search['status'] != 'ambiguous'
        or [
            dict(normal=row['normal'], offset_nm=row['offset_nm'])
            for row in search['selected']
        ]
        != ref['planes']
    ):
        raise ArithmeticError(
            'The search did not retain exactly the two reference planes'
        )
    if not all(
        separator._transitions_agree(row, ref['transition_heights_nm'])
        for row in search['selected']
    ):
        raise ArithmeticError('A selected plane has an unexpected aperture schedule')
    return dict(selection=search, sections=_sections(model, xs, ref['slabs']))


def _sections(model: Model, xs: tuple[F, F, F], slabs: list[dict]) -> list[dict]:
    atlas = ProbeAtlas(
        [site.center for site in model.atoms],
        [site.radius for site in model.atoms],
        model.probe,
    )
    sections = []
    for row in slabs:
        z = F(row['height_nm'])
        a, b, c = raised._on_slice(
            model, atlas, raised._section(model, atlas, z), [(x, F(0)) for x in xs], z
        )
        if (
            dict(west_east=a == c, west_center=a == b, center_east=b == c)
            != row['connected']
        ):
            raise ArithmeticError(
                'Native witness connectivity differs from the reference'
            )
        sections.append(
            dict(
                height_nm=str(z),
                witness_pieces=[a, b, c],
                witness_regions=len({a, b, c}),
            )
        )
    return sections


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('reference', 'observe'))
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    _write(
        args.output,
        reference()
        if args.stage == 'reference'
        else observe(read_reference(), backend=args.backend),
    )
