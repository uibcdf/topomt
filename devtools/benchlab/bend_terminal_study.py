"""Screen fixed near-terminal positions for scale-sensitive plane intersections."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import bend_section_study as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.bend_section_reference import CellSections
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.opening_bands import _by_patch
from devtools.benchlab.route_enclosure import _projection_limits
from devtools.reference_validator.model import record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _sqrt
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import dot, sub

PROTOCOL = '0b37e217cf3035be8debd60b9913a3fef2287e409215ce32fded0a8a081298ad'
MAIN = '4f1b2fe7685980f45c1ff69d360422c1e4c9bc7d64161dafd018b965a34fa8ca'


def classify(lo: F, hi: F) -> dict:
    """Keep unresolved signs when the projection bracket includes zero."""
    if lo > hi:
        raise ValueError('Reversed interval')
    return dict(
        margin_nm=[str(lo), str(hi)],
        state='hit' if lo > 0 else 'miss' if hi < 0 else 'unresolved',
    )


def margin(pieces: list, endpoint: tuple, station: tuple, normal: tuple) -> dict:
    """Bound the furthest signed reach of a connected opening relative to the plane."""
    orientation = dot(sub(station, endpoint), normal)
    if not orientation:
        raise ValueError('Endpoint in the plane')
    axis = normal if orientation > 0 else tuple(-x for x in normal)
    _, high = _projection_limits(pieces, station, axis)
    distance = high * _sqrt(F(dot(axis, axis)), 128)
    return classify(distance.lower, distance.upper)


def select(rows: list[dict]) -> dict | None:
    """Choose the most separated discordant signs, preferring the smaller index."""

    def rank(row):
        gap = min(abs(F(x)) for t in row['trials'] for x in t['margin_nm'])
        return gap, -row['k']

    candidates = [
        r for r in rows if {t['state'] for t in r['trials']} == {'hit', 'miss'}
    ]
    return max(candidates, key=rank, default=None)


def _scan(stations, end, pieces):
    rows = []
    for k in range(1, 33):
        i = k if end == 0 else 1024 - k
        s = stations[i]
        trials = []
        for span in (64, 128):
            n = study.aperture.normal(stations, i, span)
            limit = margin(pieces, stations[end]['position'], s['position'], n)
            trials.append(dict(half_span=str(F(span, 1024)), normal=list(n), **limit))
        rows.append(
            dict(
                k=k,
                fraction=str(F(i, 1024)),
                arc_nm=s['arc_nm'],
                parameter=str(s['parameter']),
                position_nm=list(map(str, s['position'])),
                trials=trials,
            )
        )
    return rows


@attributed('geometry', route='benchlab', retain=False)
def survey(certificate: Path | None = None) -> dict:
    """Check projected intersections and verify the selected cuts in both directions."""
    if (
        sha256(
            study.PLAN.with_name('bend_terminal_protocol.md').read_bytes()
        ).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Changed terminal protocol')
    main = _read(study.PLAN.parents[1] / 'evidence/dfnd_bend_sections_v1.json.gz', MAIN)
    model, route, _ = study.inputs()
    data, parents, _ = study._native(model, route, 'python')
    if main['result_key'] != route['key'] or main['model_sha256'] != model.digest:
        raise ValueError('Different primary query')
    path = study.center._path(route['metrics'])
    stations = study.aperture.sample(path, 1024)
    graph = data.dfn.region_graph
    by_patch = _by_patch(model, graph)
    cases = {}
    solver = None
    for end, key in ((0, 'start'), (-1, 'end')):
        oid = study._opening(graph, study.locate(data, path[end]))
        pieces = [
            t for pid in graph['openings'][oid - 1]['patch_ids'] for t in by_patch[pid]
        ]
        rows = _scan(stations, end, pieces)
        for trial in rows[3]['trials']:
            (old,) = [
                c
                for c in main['cuts']
                if c['fraction'] == rows[3]['fraction']
                and c['half_span'] == trial['half_span']
            ]
            if (
                old['normal'] != trial['normal']
                or old['position_nm'] != rows[3]['position_nm']
                or (trial['state'] == 'hit') != (oid in old['present'])
            ):
                raise ValueError('Projection disagrees with the main control')
        candidate = select(rows)
        result = dict(opening=oid, rows=rows, selected=None, cuts=[])
        cases[key] = result
        if candidate is None:
            continue
        if solver is None:
            proof = (
                json.loads(certificate.read_bytes())
                if certificate
                else topology_certificate(model)
            )
            if record_digest(proof) != main['certificate_sha256']:
                raise ValueError('Changed certificate')
            solver = CellSections(model, proof)
            _, regions, patches = study._bind(solver, data, parents, path)
        result['selected'] = candidate['k']
        for trial in candidate['trials']:
            plane = {
                k: candidate[k]
                for k in ('fraction', 'arc_nm', 'parameter', 'position_nm')
            }
            plane.update(
                archive=None, normal=trial['normal'], half_span=trial['half_span']
            )
            cut = study._measure(
                model,
                data,
                path,
                plane,
                solver,
                regions,
                patches,
                regions[route['passage']['component']],
            )
            if (oid in cut['present']) != (trial['state'] == 'hit'):
                raise ValueError(
                    'Selected cut disagrees with its projected intersection'
                )
            result['cuts'].append(cut)
    return dict(
        schema='topomt.benchlab.bend-terminals/1',
        protocol_sha256=PROTOCOL,
        main_sha256=MAIN,
        model_sha256=model.digest,
        result_key=route['key'],
        ends=cases,
        scientific_attribution=data.attribution,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--certificate', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a fresh destination for the receipt')
    _write(args.output, survey(args.certificate))
