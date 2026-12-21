"""Refine competing sampled throats along an independently checked bend."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import bend_section_study as sections
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.bend_terminal_study import MAIN
from devtools.benchlab.corridor_path import measure
from devtools.benchlab.geometric_votes import _write
from devtools.reference_validator.model import record_digest
from devtools.reference_validator.power_cells import topology_certificate

PROTOCOL = '887d8efbabf046f77a395cd9557a0c17661bdc7be520980e77d108f170dc4e21'
APERTURE = sections.aperture
CASE = APERTURE.CASE.parent / 'curved_tube_120'
SPANS = (F(1, 16), F(1, 8))
GRID = 32


def possible_minima(rows: list[dict]) -> list[dict]:
    """Keep every sampled candidate compatible with the area enclosures."""
    bounds = [tuple(map(F, row['area_nm2'])) for row in rows]
    if not bounds or any(not 0 < lo <= hi for lo, hi in bounds):
        raise ValueError('Each section needs an ordered, positive area interval')
    upper = min(hi for _, hi in bounds)
    return [r for r, (lo, _) in zip(rows, bounds, strict=True) if lo <= upper]


def by_span(rows: list[dict]) -> dict[F, list[dict]]:
    """Group measured sections by the scale of their tangent estimate."""
    return {span: [r for r in rows if F(r['half_span']) == span] for span in SPANS}


def refinement(rows: list[dict]) -> list[int]:
    """Return the two half-grid neighbors of each coarse minimum candidate."""
    return sorted(
        {
            int(F(r['fraction']) * GRID) + delta
            for group in by_span(rows).values()
            for r in possible_minima(group)
            for delta in (-1, 1)
        }
    )


def _archive():
    return _read(
        sections.PLAN.parents[1] / 'evidence/dfnd_bend_sections_v1.json.gz', MAIN
    )


def coarse() -> list[dict]:
    """Read independently checked pieces of the thirty registered interior cuts."""
    rows = []
    for cut in _archive()['cuts']:
        piece = cut['parts'][cut['selected']]
        if 'area_nm2' in piece:
            rows.append(
                {
                    k: cut[k]
                    for k in (
                        'fraction',
                        'half_span',
                        'arc_nm',
                        'normal',
                        'position_nm',
                        'reachable',
                    )
                }
                | dict(area_nm2=piece['area_nm2'])
            )
    return rows


def _new_cut(
    model,
    data,
    path,
    station,
    n,
    index,
    span,
    checker,
    owners,
    outlets,
    channel,
    area_solver,
):
    p = station['position']
    axis = dict(
        fraction=str(F(index, GRID)),
        half_span=str(span),
        position_nm=list(map(str, p)),
        arc_nm=station['arc_nm'],
        parameter=str(station['parameter']),
        normal=list(n),
        archive=None,
    )
    checked = sections._measure(
        model, data, path, axis, checker, owners, outlets, channel
    )
    cut = area_solver.cut(p, n)
    record = APERTURE._record(cut)
    if (
        cut.selected is None
        or len(checked['hits']) != 1
        or checked['hits'][0]['coplanar_next']
    ):
        raise ArithmeticError(
            'Refinement does not select a unique crossing of the route'
        )
    choice = record['parts'][cut.selected]
    selected = checked['parts'][checked['selected']]
    if choice['witness_nm'] != selected['witness_nm']:
        raise ArithmeticError('The area calculation selected a different component')
    return dict(
        fraction=axis['fraction'],
        half_span=axis['half_span'],
        arc_nm=axis['arc_nm'],
        position_nm=axis['position_nm'],
        normal=axis['normal'],
        reachable=checked['reachable'],
        reference_piece=selected['reference_piece'],
        reference_owner=selected['region'],
        area_nm2=choice['area_nm2'],
    )


def survey(certificate: Path | None = None) -> dict:
    """Verify all new planes independently and keep scale-dependent minima."""
    if sha256((CASE / 'bend_throat_protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The bend refinement protocol changed')
    archive = _archive()
    model, route, _ = sections.inputs()
    data, parents, _ = sections._native(model, route, 'python')
    proof = (
        json.loads(certificate.read_bytes())
        if certificate
        else topology_certificate(model)
    )
    if record_digest(proof) != archive['certificate_sha256']:
        raise ValueError('Changed bend topology certificate')
    path = sections.center._path(route['metrics'])
    checker = sections.CellSections(model, proof)
    _, owners, outlets = sections._bind(checker, data, parents, path)
    channel = owners[route['passage']['component']]
    area_solver = APERTURE.Sections(model)
    baseline = coarse()
    indices = refinement(baseline)
    stations = APERTURE.sample(path, GRID)
    added = []
    for index in indices:
        for span in SPANS:
            n = APERTURE.normal(stations, index, int(GRID * span))
            added.append(
                _new_cut(
                    model,
                    data,
                    path,
                    stations[index],
                    n,
                    index,
                    span,
                    checker,
                    owners,
                    outlets,
                    channel,
                    area_solver,
                )
            )
    candidates = {
        str(k): possible_minima(rows) for k, rows in by_span(baseline + added).items()
    }
    clearance = measure(model, path)
    if (
        not clearance['clear']
        or clearance['capacity_nm'] != route['metrics']['capacity_nm']
    ):
        raise ArithmeticError(
            'The recovered route no longer matches the all-atom clearance'
        )
    return dict(
        schema='topomt.benchlab.curved-throat/1',
        protocol_sha256=PROTOCOL,
        source_plane_sha256=MAIN,
        route_sha256=APERTURE.BEND,
        result_key=route['key'],
        checked=added,
        coarse_minima={
            str(k): possible_minima(rows) for k, rows in by_span(baseline).items()
        },
        area_minima=candidates,
        common_stations=sorted(
            set.intersection(
                *({r['fraction'] for r in group} for group in candidates.values())
            )
        ),
        clearance={k: clearance[k] for k in ('limits', 'capacity_nm', 'length_nm')},
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--certificate', type=Path)
    args = parser.parse_args()
    _write(args.output, survey(args.certificate))
