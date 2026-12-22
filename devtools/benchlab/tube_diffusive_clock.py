"""Compare region and entry-face clocks on the same checked strict DFN."""

import argparse
import json
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

from devtools.benchlab import tube_core_fields
from devtools.benchlab.crossing_area import inventory
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.regional_volumes import regional_volumes
from devtools.benchlab.shape_study import locate
from devtools.benchlab.tube_diffusion_reference import (
    CASES,
    DIFFUSION,
    PROTOCOL,
    TubeCase,
    observations,
    read_case,
)
from devtools.reference_validator.verify._interval import _outward
from topomt._ackredit import attributed, scientific_call


@dataclass(frozen=True)
class Crossing:
    """Physical patch, its two sided distances or one absorbing side."""

    regions: tuple[int, ...]
    distance: tuple[float, ...]
    area: float
    cap: int | None = None

    @property
    def flow(self) -> float:
        return float(DIFFUSION) * self.area


def _enclosure(value):
    area = _outward(value, 128)
    return [str(area.lower), str(area.upper)]


def _midpoint(value):
    if value.lower <= 0:
        raise ArithmeticError('A transport support needs a positive certified measure')
    return float((value.lower + value.upper) / 2)


def _crossings(case, graph, patch_areas, seam_areas):
    centers = {a.source_id: np.asarray(a.center, dtype=float) for a in case.model.atoms}
    cells = {
        c['tetrahedron_id']: np.mean([centers[i] for i in c['atom_indices']], axis=0)
        for c in graph['cells']
        if c['region_ids']
    }
    by_region = {n['id']: cells[n['tetrahedron_id']] for n in graph['nodes']}

    def crossing(patch, region_ids, bound, cap=None):
        a, b, c = [centers[i] for i in patch['atom_indices']]
        normal = np.cross(b - a, c - a)
        normal /= np.linalg.norm(normal)
        distances = tuple(
            abs(float(np.dot(by_region[r] - a, normal))) for r in region_ids
        )
        if any(x <= 0 for x in distances):
            raise ArithmeticError('A carrier centroid lies on its portal plane')
        return Crossing(tuple(region_ids), distances, _midpoint(bound), cap)

    caps = (float(case.box.lower[case.axis]), float(case.box.upper[case.axis]))
    records = []
    for patch in graph['patches']:
        area = patch_areas[patch['id']]
        if patch['on_hull']:
            coordinates = {centers[i][case.axis] for i in patch['atom_indices']}
            if len(coordinates) != 1 or not coordinates <= set(caps):
                raise ArithmeticError('An unexpected lateral outlet changes the clock')
            records.append(
                crossing(
                    patch, patch['region_ids'], area, caps.index(coordinates.pop())
                )
            )
        elif len(patch['region_ids']) == 2:
            records.append(crossing(patch, patch['region_ids'], area))
    for seam in graph['seams']:
        patch = graph['patches'][seam['patch_ids'][0]]
        records.append(crossing(patch, seam['region_ids'], seam_areas[seam['id']]))
    return records


def _region_clock(volumes, crossings):
    edges = []
    exits = np.zeros((len(volumes), 2))
    for link in crossings:
        weight = link.flow / sum(link.distance)
        if link.cap is None:
            a, b = link.regions
            edges.append((a, b, weight))
        else:
            (a,) = link.regions
            exits[a, link.cap] += weight
    return edges, exits


def _entry_face_clock(volumes, crossings):
    n = len(volumes)
    edges, ports, absorbed = [], [], []
    storage = list(volumes / 2)
    denominator = np.zeros(n)
    sides = {}
    for link in crossings:
        indices = []
        for region, distance in zip(link.regions, link.distance, strict=True):
            index = len(storage)
            share = link.area * distance
            storage.append(share)
            denominator[region] += share
            ports.append((region, index))
            indices.append(index)
            edges.append((region, index, 2 * link.flow / distance))
        across = 2 * link.flow / sum(link.distance)
        if link.cap is None:
            a, b = indices
            edges.append((a, b, across))
        else:
            (i,) = indices
            (r,) = link.regions
            # Preserve parallel absorbing patches in the receiving role.
            sides.setdefault((r, link.cap), []).append((i, link.distance[0], link.area))
            absorbed.append((i, link.cap, across))
    exits = np.zeros((len(storage), 2))
    for i, cap, conductance in absorbed:
        exits[i, cap] += conductance
    for r, i in ports:
        storage[i] *= (volumes[r] / 2) / denominator[r]
    for r in range(n):
        extra = sum(storage[i] for region, i in ports if region == r)
        if not np.isclose(storage[r] + extra, volumes[r], rtol=1e-12, atol=0):
            raise ArithmeticError('Entry-face states do not conserve regional storage')
    return np.asarray(storage), edges, exits, sides


def _solve(storage, edges, exits) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    a, b, weights = map(np.asarray, zip(*edges, strict=True))
    size = len(storage)
    adj = coo_matrix(
        (np.r_[weights, weights], (np.r_[a, b], np.r_[b, a])), shape=(size, size)
    ).tocsc()
    degree = np.asarray(adj.sum(axis=1)).ravel() + exits.sum(axis=1)
    matrix = diags(degree, format='csc') - adj
    factor = scientific_call('scipy', splu, matrix)
    time = factor.solve(storage)
    high = factor.solve(exits[:, 1])
    both = factor.solve(exits)
    joint = factor.solve(storage * high)
    if (
        np.max(np.abs(both.sum(axis=1) - 1)) > 1e-9
        or time.min() <= 0
        or max(
            np.max(np.abs(matrix @ v - rhs))
            for v, rhs in (
                (time, storage),
                (high, exits[:, 1]),
                (joint, storage * high),
            )
        )
        > 1e-9
    ):
        raise ArithmeticError('The strict DFN clock failed its balance equations')
    return time, high, joint


def _preparation(case, label, position, regions, cap_sides):
    cap = {'near_low': 0, 'near_high': 1}.get(label)
    ends = (case.box.lower[case.axis], case.box.upper[case.axis])
    starts, weights, entry = [], [], 0
    for region in regions:
        options = (
            [
                (i, a)
                for i, d, a in cap_sides.get((region, cap), ())
                if abs(float(position[case.axis] - ends[cap])) < d / 2
            ]
            if cap is not None
            else []
        )
        if not options:
            starts.append(region)
            weights.append(1 / len(regions))
            continue
        total = sum(a for _, a in options)
        for i, area in options:
            starts.append(i)
            weights.append(area / total / len(regions))
            entry += 1
    return starts, np.asarray(weights), entry


@attributed('component_analysis', route='benchlab')
def clock(case: TubeCase) -> dict:
    """Predict transport using verified local measures and fixed conductances."""
    data = native_data(case.model, backend='python')
    graph = data.dfn.region_graph
    if graph is None or len(graph['components']) != 1 or len(graph['openings']) != 2:
        raise ArithmeticError(
            'The frozen phase requires one strict component and two outlets'
        )
    total, regional = regional_volumes(case.model, graph)
    patch_areas, seam_areas = inventory(case.model, graph)
    links = _crossings(case, graph, patch_areas, seam_areas)
    storage = np.array([_midpoint(regional[i]) for i in range(len(regional))])
    edges, exits = _region_clock(storage, links)
    volume2, edges2, exits2, sides = _entry_face_clock(storage, links)
    solved = _solve(storage, edges, exits)
    refined = _solve(volume2, edges2, exits2)
    starts = {}
    for label, p in case.starts.items():
        regions = locate(data, p)['region_ids']
        launch, weights, entry = _preparation(case, label, p, regions, sides)
        starts[label] = dict(
            region=observations(
                *solved,
                regions,
                np.full(len(regions), 1 / len(regions)),
                extra={'states': regions},
            ),
            entry_face=observations(
                *refined,
                launch,
                weights,
                extra={
                    'states': launch,
                    'entry_ports': entry,
                    'weights': weights.tolist(),
                },
            ),
        )
    return dict(
        case=case.name,
        model_sha256=case.model.digest,
        protocol_sha256=PROTOCOL,
        result_key=data.dfn.parameters['result_key'],
        source_attribution=data.attribution,
        regional_total_nm3=float(storage.sum()),
        entry_face_total_nm3=float(volume2.sum()),
        total_free_nm3=_enclosure(total),
        region_volumes_nm3={i: _enclosure(v) for i, v in regional.items()},
        states=dict(region=len(storage), entry_face=len(volume2)),
        patches=len(patch_areas),
        seams=len(seam_areas),
        starts=starts,
    )


def compare(reference, predicted):
    """Score both clocks against the same final spatial grid, without fitting."""
    if any(
        reference[k] != predicted[k] for k in ('case', 'protocol_sha256')
    ) or reference['model_sha256'] != predicted.get(
        'identical_physical_support_sha256', predicted['model_sha256']
    ):
        raise ValueError('The independently solved and strict DFN inputs differ')
    spatial = reference['grids'][-1]['starts']
    comparison = {}
    for scheme in ('region', 'entry_face'):
        errors = {}
        for label, truth in spatial.items():
            answer = predicted['starts'][label][scheme]
            errors[label] = dict(
                relative_mean=(answer['mean_ns'] - truth['mean_ns']) / truth['mean_ns'],
                exit_high=answer['exit_high'] - truth['exit_high'],
            )
        worst_time = max(abs(r['relative_mean']) for r in errors.values())
        worst_probability = max(abs(r['exit_high']) for r in errors.values())
        comparison[scheme] = dict(
            errors=errors,
            max_relative_mean=worst_time,
            max_exit_high=worst_probability,
            passes=reference['resolution_agreed']
            and worst_time <= 0.1
            and worst_probability <= 0.05,
        )
    return comparison


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('reference', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--buried-control', action='store_true')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a fresh output path')
    expected = json.loads(args.reference.read_text())
    case = read_case(args.case)
    if args.buried_control:
        if case.name != 'two_chambers':
            parser.error('The buried-atom transfer belongs to the two-chamber tube')
        alternate = tube_core_fields.fixture(float(case.model.probe), 'buried')
        result = clock(replace(case, model=alternate))
        result['identical_physical_support_sha256'] = case.model.digest
    else:
        result = clock(case)
    result['comparison'] = compare(expected, result)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
