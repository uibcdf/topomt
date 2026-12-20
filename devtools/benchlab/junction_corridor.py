"""Quantify physical corridor support across the frozen junction cuts."""

import argparse
import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path

from devtools.benchlab import unequal_junction as junction
from devtools.benchlab.atomic_junction_reference import LAB, atomic_fixture
from devtools.benchlab.atomic_junction_study import REF_SHA
from devtools.benchlab.bend_section_reference import CellSections
from devtools.benchlab.chamber_boundary_area import area_bounds
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.graph_arms_study import _source
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.regional_volumes import agree, regional_volumes
from devtools.benchlab.shape_study import locate
from devtools.benchlab.y_cut_study import _mean, _volume
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _exact, _outward

CASES = ('four_arm_crossing', 'paired_channel_junctions')
CASE = LAB / CASES[1]
PROTOCOL = '522dfae260dce26d269474ac2b2306d047681022459dc788954dd478bb24d710'
GRAPH_SHA = {
    'four_arm_crossing': '730ce57aafe66d85349f18fed46312668a1a8c24282e2a8e44590cb8f4689d33',
    'paired_channel_junctions': 'f8cca051e07ba7b3719de50ec9ccc1c1c6e683259555f4e4733f3565c1cf8886',
}


def _box(site, spacing):
    return Box(
        point([(v - F(1, 2)) * spacing for v in site]),
        point([(v + F(1, 2)) * spacing for v in site]),
    )


def reference_boxes(case: str) -> tuple[list[Box], Box | None]:
    """Read the fixed junction voxels and the single reference connector."""
    _, cfg, _ = atomic_fixture(case)
    ref = _source(LAB / case / 'reference_v1.json', REF_SHA[case])
    spacing = F(cfg['spacing_nm'])
    zones = [_box(site, spacing) for site in cfg['junction_centers']]
    bridges = [r for r in ref['cut_pieces'] if not r['mouths']]
    if not bridges:
        return zones, None
    (bridge,) = bridges
    (site,) = bridge['sites']
    if bridge['junctions'] != [0, 1]:
        raise ValueError('Expected one voxel between the two reference junctions')
    box = _box(site, spacing)
    if zones[0].upper[0] != box.lower[0] or box.upper[0] != zones[1].lower[0]:
        raise ValueError('The connector does not meet both junction voxels')
    return zones, box


def physical_sections(case: str) -> dict:
    """Check section components, original exits and full free areas independently."""
    model, cfg, _ = atomic_fixture(case)
    if not isinstance(model.domain, Box):
        raise ValueError('Expected an axis-aligned reference hull')
    ref = _source(LAB / case / 'reference_v1.json', REF_SHA[case])
    solver = CellSections(model, topology_certificate(model))
    spacing = F(cfg['spacing_nm'])
    anchors = {
        name: point([v * spacing for v in site])
        for name, site in cfg['mouth_centers'].items()
    }
    check = solver.checker.query_anchors(anchors=anchors, pairs=[])
    names = {row['boundary_patch_id']: name for name, row in check['locations'].items()}
    if (
        check['topology_certificate_sha256'] != ref['topology_certificate_sha256']
        or solver.checker.result['n_components'] != ref['regions']
        or solver.checker.result['n_boundary_patches'] != ref['openings']
        or names != {pid: name for name, pid in ref['mouth_openings'].items()}
    ):
        raise ValueError('Changed independent region or outlet evidence')
    planes = {}
    for x in (-spacing / 2, F(0), spacing / 2):
        section = solver.cut(point((x, 0, 0)), (1, 0, 0))
        corners = tuple(
            point((x, y, z))
            for y, z in product(
                (model.domain.lower[1], model.domain.upper[1]),
                (model.domain.lower[2], model.domain.upper[2]),
            )
        )
        area = area_bounds(model, corners, depth=11)
        if area[0] <= 0:
            raise ValueError('Unresolved free section area')
        planes[str(x)] = dict(
            area_nm2=list(map(str, area)),
            parts=[sorted(names[i] for i in r['openings']) for r in section.parts],
            axis_piece=section.locate(point((x, 0, 0))),
        )
    return dict(certificate=check['topology_certificate_sha256'], planes=planes)


def _volume_a3(interval):
    return _volume(_outward(_exact(1000) * interval, 80))


def _bridge_volumes(cut, zones, weights, inside, total):
    """Partition the true connector voxel by its assigned role."""
    all_ids = set(weights)
    bridge_ids = set().union(
        *(
            set(row['regions'])
            for row in cut['residual']
            if not row['mouths'] and len(row['zones']) == 2
        )
    )
    if zones & bridge_ids:
        raise ValueError('A region was assigned to both a zone and the connector')
    values = {
        'within_junctions': _sum(inside[i] for i in zones),
        'within_bridge': _sum(inside[i] for i in bridge_ids),
        'elsewhere': _sum(inside[i] for i in all_ids - zones - bridge_ids),
    }
    if not agree(_sum(values.values()), total):
        raise ArithmeticError(
            'Connector assignments do not reproduce the physical volume'
        )
    return dict(
        **{f'{key}_A3': _volume_a3(value) for key, value in values.items()},
        **junction._errors(
            _sum(weights[i] for i in bridge_ids), values['within_bridge'], total
        ),
    )


def score(case, model, data, graph, baseline):
    """Compare equal graph hypotheses against the fixed physical reference."""
    _, cfg, _ = atomic_fixture(case)
    saved = _source(LAB / case / 'dfnd_v1.json', GRAPH_SHA[case])
    (original,) = saved['components']
    pred = baseline['inference']
    if (
        baseline['public'] != {'channel': 1, 'mouth': 4}
        or pred != original['inference']
    ):
        raise ValueError('Review public inventory or changed graph prediction')
    spacing = F(cfg['spacing_nm'])
    centers = [point([v * spacing for v in site]) for site in cfg['junction_centers']]
    targets, connector = reference_boxes(case)
    _, weights = regional_volumes(model, graph)
    clipped = [regional_volumes(model, graph, box) for box in targets]
    connector_values = (
        None if connector is None else regional_volumes(model, graph, connector)
    )
    names = {
        _opening(graph, locate(data, point([v * spacing for v in site]))): name
        for name, site in cfg['mouth_centers'].items()
    }
    if None in names or len(names) != 4:
        raise ValueError('Could not bind all reference mouths')
    center_regions = [set(locate(data, p)['region_ids']) for p in centers]
    reference_groups = [sorted(group) for group in cfg['expected_terminal_groups']]
    positions = {
        node['id']: junction._point(node['witness_nm']) for node in graph['nodes']
    }
    candidates = {
        f'width_{cut["extra_hops"]}': cut for cut in pred['widths'] if cut['valid']
    } | pred['thinned']
    evaluated = {}
    for label, cut in candidates.items():
        zones = set().union(*(set(z) for z in cut['zones']))
        pooled = junction._errors(
            _sum(weights[i] for i in zones),
            _sum(values[i] for _, values in clipped for i in zones),
            _sum(volume for volume, _ in clipped),
        )
        individual = []
        for members, mouth_ids in zip(cut['zones'], cut['terminal_arms'], strict=True):
            arms = sorted(names[k] for k in mouth_ids)
            if arms in reference_groups:
                j = reference_groups.index(arms)
                volume, values = clipped[j]
                mean = _mean(positions, members)
                distance2 = sum(
                    (a - b) ** 2 for a, b in zip(mean, centers[j], strict=True)
                )
                row = dict(
                    matched_reference=j,
                    arms=arms,
                    witness_mean_error_A=10 * float(distance2) ** 0.5,
                    contains_center=bool(center_regions[j].intersection(members)),
                    **junction._errors(
                        _sum(weights[i] for i in members),
                        _sum(values[i] for i in members),
                        volume,
                    ),
                )
            else:
                row = dict(matched_reference=None, arms=arms)
            individual.append(row)
        bridge = None
        if connector_values is not None:
            total, inside = connector_values
            bridge = _bridge_volumes(cut, zones, weights, inside, total)
        evaluated[label] = dict(
            degrees=cut['degrees'],
            regions=len(zones),
            pooled=pooled,
            individual=individual,
            connector=bridge,
        )
    return dict(
        junction_volume_A3=_volume_a3(_sum(volume for volume, _ in clipped)),
        connector_volume_A3=(
            None if connector_values is None else _volume_a3(connector_values[0])
        ),
        candidates=evaluated,
    )


def main() -> None:
    """Write one bounded reference, prediction or scoring stage."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('stage', choices=('reference', 'prediction', 'score'))
    parser.add_argument('scratch', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    if sha256((CASE / 'corridor_protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed corridor scoring protocol')
    if args.stage == 'reference':
        _write(
            args.scratch / f'{args.case}.reference.json.gz',
            physical_sections(args.case),
        )
        return
    model, _, _ = atomic_fixture(args.case)
    data, graph, _, baseline = junction.native(model, args.backend)
    prefix = f'{args.case}.{args.backend}'
    prediction = args.scratch / f'{prefix}.prediction.json.gz'
    if args.stage == 'prediction':
        _write(prediction, baseline)
        return
    if json.loads(gzip.decompress(prediction.read_bytes())) != baseline:
        raise ValueError('Changed graph since prediction')
    result = score(args.case, model, data, graph, baseline)
    _write(args.scratch / f'{prefix}.score.json.gz', result)


if __name__ == '__main__':
    main()
