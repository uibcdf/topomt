"""Measure the T-Rux incident locator inside an unchanged public DFND route."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from statistics import median
from time import perf_counter
from unittest.mock import patch

import numpy as np

from devtools.benchlab.anchor_query_profile import _fixture
from devtools.benchlab.public_section_exits import _snapshot
from devtools.benchlab.trux_receiving import provenance
from topomt import pyunitwizard as puw
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
from topomt.dfnd import _anchor as anchor
from topomt.dfnd._trux import _load_trux
from topomt.dfnd.api import _topography_from_dfnd_result

_OUTPUTS = {'simplices', 'neighbors', 'neighbor_slots', 'faces', 'edges'}


def _binary64(point):
    try:
        row = tuple(map(float, point))
    except OverflowError:
        return None
    return row if tuple(map(F, row)) == point else None


class _IncidentCandidates:
    """Use the provider's own oriented cells and match by four input sites."""

    def __init__(self, mesh, tetrahedra):
        self.mesh = mesh
        row_ids = {tuple(sorted(row)): i for i, row in enumerate(tetrahedra.tolist())}
        self.rows = np.asarray([row_ids[tuple(sorted(row))] for row in mesh.simplices])
        np.testing.assert_array_equal(np.sort(self.rows), np.arange(len(tetrahedra)))

    def query(self, queries):
        return self.mesh.locate_incident(np.asarray(queries, dtype=np.float64))

    def candidates(self, point, boxes):
        binary = _binary64(point)
        if binary is None:
            return boxes.candidates(point) if boxes is not None else None
        return np.sort(self.rows[self.query([binary]).cells])

    def audit(self, data, atlas, answers):
        binary = {p: v for p in answers if (v := _binary64(p)) is not None}
        result = self.query(list(binary.values()))
        tetrahedra = data.network.tetra_atoms
        status = {'outside': 0, 'interior': 1, 'boundary': 2}
        for i, point in enumerate(binary):
            start, stop = result.offsets[i : i + 2]
            actual = {}
            for row, mask in zip(
                result.cells[start:stop], result.zero_masks[start:stop]
            ):
                cell = self.mesh.simplices[row].tolist()
                actual[int(self.rows[row])] = {
                    tuple(sorted(cell[:slot] + cell[slot + 1 :]))
                    for slot in range(4)
                    if mask & (1 << slot)
                }
            expected = {
                row: set(faces)
                for row, _, faces in anchor._containing_cells(
                    atlas, tetrahedra, tuple(x * atlas.scale for x in point)
                )
            }
            if (
                actual != expected
                or len(actual) != stop - start
                or result.status[i] != status[answers[point]['hull']]
            ):
                raise ArithmeticError(f'Provider incidence differs at {point}')
        return len(binary)


def _prepare(trx, model, backend, repeats):
    xyz = np.array([[float(x) for x in a.center] for a in model.atoms])
    elapsed = {False: [], True: []}
    for iteration in range(repeats):
        for with_locator in (False, True) if iteration % 2 == 0 else (True, False):
            outputs = _OUTPUTS | {'locator'} if with_locator else _OUTPUTS
            start = perf_counter()
            received = trx.triangulate_with_report(
                xyz, outputs=outputs, tie_policy='symbolic', execution='cpu', threads=1
            )
            elapsed[with_locator].append(perf_counter() - start)
            if with_locator:
                located = received
            else:
                plain = received
        for name in ('simplices', 'neighbors', 'neighbor_slots'):
            np.testing.assert_array_equal(
                getattr(located.mesh, name), getattr(plain.mesh, name)
            )
    # Receive the very same checked T-Rux buffers used by the timing arms.
    with patch.object(trx, 'triangulate_with_report', return_value=located):
        network = DelaunayFlowNetwork.from_coordinates_and_radii(
            puw.quantity(xyz, 'nm'),
            puw.quantity([float(a.radius) for a in model.atoms], 'nm'),
            atom_indices=[a.source_id for a in model.atoms],
            triangulation_provider='trux',
            trux_tie_policy='symbolic',
        )
    query = DFNDQuery(
        probe_radius=float(model.probe), connectivity_policy='shared_faces'
    )
    raw = network.get_topography(query=query, backend=backend, min_size=0)
    topo = _topography_from_dfnd_result(None, network, raw)
    start = perf_counter()
    locator = _IncidentCandidates(located.mesh, network.tetra_atoms)
    map_seconds = perf_counter() - start
    return (
        topo,
        locator,
        dict(
            no_locator_mesh_s=median(elapsed[False]),
            with_locator_mesh_s=median(elapsed[True]),
            row_mapping_s=map_seconds,
            locator_bytes=located.mesh.locator.nbytes,
            row_mapping_bytes=locator.rows.nbytes,
        ),
    )


def _digest(value):
    return sha256(json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()


def _compare(topo, locator, route, intervals, backend, repeats):
    data = topo.dfnd
    graph = data.dfn.region_graph
    before = _snapshot(topo)
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    original = anchor._locate_anchor

    def profile():
        row = topo.get_feature_route_access(
            parent.feature_id, route, intervals=intervals, backend=backend
        )
        if row['status'] != 'measured':
            raise ArithmeticError(f'The declared route is unavailable: {row["reason"]}')
        return row

    def trace(use_locator):
        answers, eligible_times = {}, []

        def locate(data, graph, position, atlas, *, boxes=None, binned_fit=False):
            if use_locator:
                boxes = _CandidateFilter(locator, boxes)
            binary = _binary64(position) is not None
            start = perf_counter()
            hit = original(
                data, graph, position, atlas, boxes=boxes, binned_fit=binned_fit
            )
            if binary:
                eligible_times.append(perf_counter() - start)
            answers[position] = hit
            return hit

        with patch.object(anchor, '_locate_anchor', locate):
            key = _digest(profile())
        return key, answers, sum(eligible_times)

    ref_key, reference, _ = trace(False)
    key, observed, _ = trace(True)
    if key != ref_key or observed != reference:
        raise ArithmeticError('T-Rux changed the route profile or its anchor answers')

    # Independently verify the provider masks, even though the timed
    # candidate path still resolves planes and scientific ownership itself.
    atlas = anchor._probe_atlas(data.network, data.dfn.query.probe_radius, backend)
    controls = [tuple(map(F, xyz)) for xyz in data.network.atom_coords[::13].tolist()]
    controls.append(tuple(map(F, data.network.atom_coords.max(axis=0) + 1.0)))
    all_answers = dict(reference)
    for point in controls:
        all_answers[point] = original(data, graph, point, atlas)
    checked = locator.audit(data, atlas, all_answers)

    def with_locator(data, graph, position, atlas, *, boxes=None, binned_fit=False):
        return original(
            data,
            graph,
            position,
            atlas,
            boxes=_CandidateFilter(locator, boxes),
            binned_fit=binned_fit,
        )

    records = {False: [], True: []}
    for i in range(repeats):
        for use_locator in (False, True) if i % 2 == 0 else (True, False):
            call = with_locator if use_locator else original
            with patch.object(anchor, '_locate_anchor', call):
                start = perf_counter()
                row = profile()
                records[use_locator].append(perf_counter() - start)
            if _digest(row) != ref_key:
                raise ArithmeticError('The timed profile changed its answer')

    eligible_times = [trace(False)[2] for _ in range(3)]
    if _snapshot(topo) != before:
        raise ArithmeticError(
            'The queries changed the original wet, dry or public result'
        )
    filters, hybrid = records[False], records[True]
    return dict(
        route_sha256=ref_key,
        anchors=len(reference),
        binary64_anchors=sum(_binary64(p) is not None for p in reference),
        incidence_audit=checked,
        hull_statuses=sorted({reference[p]['hull'] for p in reference}),
        filters_s=filters,
        locator_s=hybrid,
        filters_median_s=median(filters),
        locator_median_s=median(hybrid),
        paired_saving_median_s=median(a - b for a, b in zip(filters, hybrid)),
        eligible_anchor_median_s=median(eligible_times),
        single_anchor=_single(data, graph, atlas, locator, reference, repeats),
    )


class _CandidateFilter:
    def __init__(self, locator, boxes):
        self.locator, self.boxes = locator, boxes

    def candidates(self, position):
        return self.locator.candidates(position, self.boxes)


def _single(data, graph, atlas, locator, reference, repeats):
    bounds = anchor._TetrahedronBoxes(
        data.network.atom_coords, data.network.tetra_atoms
    )
    hybrid = _CandidateFilter(locator, bounds)
    result = {}
    for name, binary in (('user_binary64', True), ('generated_rational', False)):
        p = next((p for p in reference if (_binary64(p) is not None) is binary), None)
        if p is None:
            continue
        timings = ([], [])
        for i in range(max(repeats, 9)):
            for arm in (0, 1) if i % 2 == 0 else (1, 0):
                start = perf_counter()
                hit = anchor._locate_anchor(
                    data, graph, p, atlas, boxes=(bounds, hybrid)[arm], binned_fit=True
                )
                timings[arm].append(perf_counter() - start)
                if hit != reference[p]:
                    raise ArithmeticError('Provider changed the single-anchor result')
        result[name] = dict(filters_s=median(timings[0]), locator_s=median(timings[1]))
    return result


def main():
    """Check and time both arms of the prepared route profile."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    parser.add_argument('--workload', choices=('mixed', 'dyadic'), default='mixed')
    parser.add_argument('--repeats', type=int, default=7)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error('--repeats must be positive')
    trux = _load_trux()
    model, route, intervals = _fixture(5)
    if args.workload == 'mixed':
        # Route vertices remain binary64. Half the requested widths and
        # stations use thirds in the denominator, so the same profile also
        # generates witnesses that exercise the exact rational fallback.
        intervals = [
            (0, F(i, 33), F(i + 7, 33)) if i % 2 else original
            for i, original in enumerate(intervals, 5)
        ]
    topo, locator, setup = _prepare(trux, model, args.backend, args.repeats)
    result = _compare(topo, locator, route, intervals, args.backend, args.repeats)
    print(
        json.dumps(
            dict(
                provider=provenance(trux),
                model_sha256=model.digest,
                workload=args.workload,
                tetrahedra=len(topo.dfnd.network.tetra_atoms),
                setup=setup,
                **result,
            ),
            indent=2,
        )
    )


if __name__ == '__main__':
    main()
