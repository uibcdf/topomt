"""Separate local apertures from paths that change height between walls."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path
from typing import Literal

from devtools.benchlab import oblique_separator as separator
from devtools.benchlab import overhang_pass as overhang
from devtools.benchlab import paired_overhang as paired
from devtools.benchlab.corridor_path import trace
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.oblique_anchor_transfer import _check
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.surface_pass import _read
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import segment_is_free

INPUT = 'db5a22690369af0e0dcb5e611c30d8214f51d7c79f08a786dc1ef53b21a89a7b'
PROTOCOL = '70468892e8c9f4ce6f26c59db6489a6d07ebf94d17a9e28340ad1985eb2d461f'
REFERENCE = '6bfd1958d9d8ebd751591e64b72bd8729567f3cf787cbb246bf9a89a333e5acf'
DIAGNOSTIC_HIGH_NM = F(161, 512)
PAIR_STATES = {
    'west_east': (False, False, False, False, False, False, True),
    'west_center': (False, True, False, False, False, True, True),
    'center_east': (False, False, False, True, False, False, True),
}


def fixture() -> tuple[Model, dict, tuple[F, F, F], tuple[F, F]]:
    """Raise the east column of the exact paired-column model."""
    base, cfg, xs, (west, east) = paired.fixture()
    raw = json.loads(_read('staggered_overhang_input_v1.json', INPUT))
    _read('staggered_overhang_protocol.md', PROTOCOL)
    if base.source_sha256 != raw['base_input_sha256']:
        raise ValueError('The staggered columns require the frozen paired control')
    rise = F(raw['east_column_rise_nm'])
    heights = list(map(F, raw['reference_heights_nm']))
    atoms = tuple(
        replace(site, center=point((*site.center[:2], site.center[2] + rise)))
        if site.center[0] == east
        else site
        for site in base.atoms
    )
    model = replace(base, atoms=atoms, source_sha256=INPUT)
    if not set(model.domain.vertices) <= {site.center for site in atoms}:
        raise ArithmeticError('The column intervention changed the center hull')
    return (
        model,
        dict(
            window=(heights[0], heights[-1]),
            heights=heights,
            width=cfg['slab_half_width_nm'],
            cap=F(raw['cap_height_nm']),
            handover=F(raw['coverage_handover_nm']),
            route_y=F(raw['route_y_nm']),
        ),
        xs,
        (west, east),
    )


def _covered(model: Model, x: F, bottom: F, top: F) -> bool:
    """Prove that balls cover this plane strip by uniform in-band bounds."""
    domain = model.domain
    if not isinstance(domain, Box):
        raise ValueError('Coverage needs a box footprint')
    intervals = []
    for site in model.atoms:
        sx, y, z = site.center
        residual = (
            (site.radius + model.probe) ** 2
            - (sx - x) ** 2
            - max((bottom - z) ** 2, (top - z) ** 2)
        )
        if residual >= 0:
            reach = _sqrt(residual, 128).lower
            intervals.append((y - reach, y + reach))
    end = domain.lower[1]
    for lo, hi in sorted(intervals):
        if lo > end:
            break
        end = max(end, hi)
        if end >= domain.upper[1]:
            return True
    return False


def _cover(model: Model, x: F, bottom: F, top: F) -> dict:
    pending = [(bottom, top)]
    bands: list[list[str]] = []
    for _ in range(512):
        if not pending:
            return dict(plane_x_nm=str(x), covered_bands_nm=bands)
        a, b = pending.pop()
        if _covered(model, x, a, b):
            bands.append([str(a), str(b)])
        else:
            mid = (a + b) / 2
            pending.extend(((mid, b), (a, mid)))
    raise ArithmeticError('Coverage could not be certified within the band budget')


def _route(cfg: dict, xs: tuple[F, F, F]) -> list[tuple[F, F, F]]:
    a, b, c = xs
    y, cap = cfg['route_y'], cfg['cap']
    west_z, east_z = (cfg['heights'][i] for i in (1, 3))
    return [
        point(p)
        for p in (
            (a, 0, cap),
            (a, 0, west_z),
            (a, y, west_z),
            (b, y, west_z),
            (b, y, east_z),
            (c, y, east_z),
            (c, 0, east_z),
            (c, 0, cap),
        )
    ]


def reference() -> dict:
    """Certify the local openings, complete transverse cover and capped route."""
    model, cfg, xs, (west, east) = fixture()
    transitions = {
        'west_center': paired._column_transitions(model, west, 0),
        'center_east': paired._column_transitions(model, east, paired.COPY_ID_SHIFT),
    }
    cap_height = cfg['cap']
    coverage = [
        _cover(model, east, F(0), cfg['handover']),
        _cover(model, west, cfg['handover'], cap_height),
    ]
    pairs = paired._pairs(xs)
    width = cfg['width']
    slabs = [
        _check(overhang._span(model, z - width, z + width), pairs, z)
        for z in cfg['heights']
    ]
    capped = overhang._span(model, F(0), cap_height)
    cap = _check(capped, pairs, cap_height)
    route = _route(cfg, xs)
    if not all(segment_is_free(capped, a, b) for a, b in zip(route, route[1:])):
        raise ArithmeticError('The route must remain free throughout the cap')
    if not all(cap['connected'].values()) or any(
        tuple(row['connected'][name] for row in slabs) != states
        for name, states in PAIR_STATES.items()
    ):
        raise ArithmeticError('Independent connectivity differs from the protocol')
    return dict(
        model_sha256=model.digest,
        protocol_sha256=PROTOCOL,
        planes={
            'west_center': separator._plane_record((1, 0, west)),
            'center_east': separator._plane_record((1, 0, east)),
        },
        transition_heights_nm=transitions,
        coverage=coverage,
        slabs=slabs,
        capped_at_closure=cap,
        capped_route_nm=[list(map(str, xyz)) for xyz in route],
    )


def read_reference() -> dict:
    """Read the frozen independent staggered-column results."""
    return json.loads(
        gzip.decompress(_read('staggered_overhang_reference_v1.json.gz', REFERENCE))
    )


def observe(ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Record both windows and bind the verified capped route to the DFN."""
    model, cfg, xs, _ = fixture()
    if (ref['model_sha256'], ref['protocol_sha256']) != (model.digest, PROTOCOL):
        raise ValueError('The reference is for a different staggered-column study')
    pairs = paired._pairs(xs)
    window = cfg['window']
    searches = {
        name: separator.select(model, pair, window, backend=backend)
        for name, pair in pairs.items()
    }
    diagnostic_window = window[0], DIAGNOSTIC_HIGH_NM
    diagnostic = {
        name: separator.select(model, pair, diagnostic_window, backend=backend)
        for name, pair in pairs.items()
    }
    for label, window_searches in (('registered', searches), ('extended', diagnostic)):
        for name, plane in ref['planes'].items():
            row = window_searches[name]
            if row['status'] != 'resolved':
                raise ArithmeticError(
                    f'The {label} window did not resolve a plane for {name}'
                )
            (chosen,) = row['selected']
            if dict(
                normal=chosen['normal'], offset_nm=chosen['offset_nm']
            ) != plane or not (
                separator._transitions_agree(chosen, ref['transition_heights_nm'][name])
            ):
                raise ArithmeticError(
                    f'The {label} window differs from the reference for {name}'
                )
    return dict(
        searches=searches,
        diagnostic=dict(
            window_nm=list(map(str, diagnostic_window)), searches=diagnostic
        ),
        sections=paired._sections(model, xs, ref['slabs']),
        traced_cap_route=trace(
            model,
            native_data(model, backend=backend),
            [point(tuple(map(F, xyz))) for xyz in ref['capped_route_nm']],
        ),
    )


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
