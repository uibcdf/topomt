"""Compare graph junctions with clipped volumes and physical arm incidence."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab import junction_corridor as lattice
from devtools.benchlab import y_common_planes as y
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.atomic_junction_reference import vacancy_corridors, vacancy_cut
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_extent_audit import JUNCTIONS, _junction_assignment
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.regional_volumes import regional_volumes
from devtools.benchlab.shape_study import locate
from devtools.benchlab.throat_volumes import _interval, _save, common
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.verify._interval import _exact, _Interval

PROTOCOL = '0e515daa6d68ed19b73ff2d8261c202294f35e86428e6412ed531dc0034906e7'
Y_PLANES = '79901aabd5c4efc78a2fddef28ac019349e15f73407527775eda4eb483c8c28b'


def assignment_errors(weights: dict, parts: dict, roles: dict) -> dict:
    """Bound misassigned volume and the best possible whole-region assignment."""
    misplaced, minimum = [], []
    mixed = []
    for rid, full in weights.items():
        clips = [part[rid] for part in parts.values()]
        common(full, _sum(clips))
        if sum(v.lower > 0 for v in clips) > 1:
            mixed.append(rid)
        best = _Interval(max(v.lower for v in clips), max(v.upper for v in clips))
        assigned = parts[roles[rid]][rid] if roles.get(rid) in parts else _exact(0)
        missed = full - assigned
        misplaced.append(missed.clip(F(0), missed.upper))
        gap = full - best
        minimum.append(gap.clip(F(0), gap.upper))
    return dict(
        misplaced_nm3=_save(_sum(misplaced)),
        minimum_whole_region_error_nm3=_save(_sum(minimum)),
        mixed_region_ids=sorted(mixed),
    )


def _sites(model, cfg, holes, reference, opening_ids):
    spacing = F(cfg['spacing_nm'])
    graph, _ = vacancy_corridors(model, holes, spacing)
    centers = [tuple(v) for v in cfg['junction_centers']]
    tips = {k: tuple(v) for k, v in cfg['mouth_centers'].items()}
    pieces = vacancy_cut(graph, centers, tips)
    if pieces != reference['cut_pieces']:
        raise ArithmeticError('The physical vacancy partition changed')
    parts = {f'junction:{i}': [site] for i, site in enumerate(centers)}
    for piece in pieces:
        if len(piece['mouths']) == 1 and len(piece['junctions']) == 1:
            (mouth,) = piece['mouths']
            role = f'arm:{opening_ids[mouth]}'
        elif not piece['mouths'] and piece['junctions'] == [0, 1]:
            role = 'connector'
        else:
            raise ArithmeticError('Unexpected vacancy incidence')
        parts[role] = piece['sites']
    all_sites = [tuple(site) for sites in parts.values() for site in sites]
    if len(set(all_sites)) != len(all_sites) or set(all_sites) != holes:
        raise ArithmeticError(
            'Vacancy roles must cover the free corridors without overlap'
        )
    return parts


def atomic(case: str, *, backend: Literal['python', 'rust']) -> dict:
    """Clip every role voxel and quantify errors for all admissible graph cuts."""
    old = _read(lattice.CASE / 'corridor_observations_v1.json.gz', JUNCTIONS)['cases'][
        case
    ]
    reference = lattice._source(
        lattice.LAB / case / 'reference_v1.json', lattice.REF_SHA[case]
    )
    model, cfg, holes = lattice.atomic_fixture(case)
    data, graph, _, baseline = lattice.junction.native(model, backend)
    if baseline != old['prediction']:
        raise ArithmeticError('Changed or unsupported graph prediction')
    spacing = F(cfg['spacing_nm'])
    openings = {
        name: _opening(graph, locate(data, point([x * spacing for x in site])))
        for name, site in cfg['mouth_centers'].items()
    }
    if set(openings.values()) != {o['id'] for o in graph['openings']}:
        raise ArithmeticError('The physical arms do not reach the original openings')
    sites = _sites(model, cfg, holes, reference, openings)
    total, weights = regional_volumes(model, graph)
    parts = {}
    for role, voxels in sites.items():
        contributions = [
            regional_volumes(model, graph, lattice._box(site, spacing))
            for site in voxels
        ]
        parts[role] = {
            i: _sum(values[i] for _, values in contributions) for i in weights
        }
        common(_sum(parts[role].values()), _sum(v for v, _ in contributions))
    role_volumes = {k: _sum(v.values()) for k, v in parts.items()}
    common(total, _sum(role_volumes.values()))
    inference = baseline['inference']
    cuts = {
        f'width_{c["extra_hops"]}': c for c in inference['widths'] if c['valid']
    } | inference['thinned']
    expected = set(range(len(cfg['junction_centers'])))
    alternatives, rejected = {}, {}
    for name, cut in cuts.items():
        scores = old['score']['candidates'][name]
        match = {r['matched_reference'] for r in scores['individual']}
        if match == expected and len(cut['internal_corridors']) == len(expected) - 1:
            roles = {
                int(i): role for i, role in _junction_assignment(cut, scores).items()
            }
            alternatives[name] = assignment_errors(weights, parts, roles)
        else:
            rejected[name] = dict(
                degrees=cut['degrees'], corridor_count=len(cut['internal_corridors'])
            )
    if not alternatives:
        raise ArithmeticError(
            'No graph alternative has the independently observed incidence'
        )
    return dict(
        model_sha256=model.digest,
        result_key=baseline['query_key'],
        physical_topology_sha256=reference['topology_certificate_sha256'],
        openings=openings,
        sites=sites,
        roles={
            k: dict(
                volume_nm3=_save(role_volumes[k]),
                regions_nm3={
                    str(i): _save(v) for i, v in values.items() if v.upper > 0
                },
            )
            for k, values in parts.items()
        },
        alternatives=alternatives,
        rejected=rejected,
        volume_nm3=_save(total),
    )


def common_y() -> dict:
    """Check the graph bands against the Y's certified common central box."""
    original, weights, cuts = y.source.frozen()
    model, _ = y.source.input_profile(y.source.Y)
    data, _ = y.source._receive(model, original)
    verification = _read(y.CASE / 'common_planes_v1.json.gz', Y_PLANES)
    first, second = verification['comparisons']['limit']['cuts'].values()
    if first['box_nm'] != second['box_nm'] or first['caps'] != second['caps']:
        raise ArithmeticError('The two Y cuts lack a common spatial support')
    box = Box(*(point(tuple(map(F, p))) for p in first['box_nm']))
    volume, clipped = regional_volumes(model, data.dfn.region_graph, box)
    common(volume, _interval(first['volume_A3']) / _exact(1000))
    scores = {}
    for name, cut in cuts.items():
        (regions,) = cut['zones']
        common_volume = _sum(clipped[i] for i in regions)
        missed = volume - common_volume
        predicted = _sum(weights[i] for i in regions) / _exact(1000)
        excess = predicted - common_volume
        scores[name] = dict(
            missed_nm3=_save(missed.clip(F(0), missed.upper)),
            excess_nm3=_save(excess.clip(F(0), excess.upper)),
        )
    return dict(
        box_nm=first['box_nm'],
        caps=first['caps'],
        topology_sha256=verification['topology_sha256'],
        volume_nm3=_save(volume),
        alternatives=scores,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    if (
        sha256((lattice.CASE / 'physical_parts_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The physical partition protocol changed')
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.junction-physical-parts/1',
            protocol_sha256=PROTOCOL,
            cases={case: atomic(case, backend=args.backend) for case in lattice.CASES}
            | {y.source.Y: common_y()},
        ),
    )
