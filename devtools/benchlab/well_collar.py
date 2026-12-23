"""Follow two fixed centers in matched one-mouth wells through closure and fit loss."""

import argparse
from contextlib import nullcontext
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

from devtools.benchlab.atomic_junction_reference import LAB
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.benchlab.wet_feature_baseline import _incidence
from devtools.reference_validator.model import Atom, Box, Model, point, record_digest
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest
from topomt import pyunitwizard as puw
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery, region_graph
from topomt.dfnd.api import _topography_from_dfnd_result

CASE = LAB / 'matched_well_collar'
PROTOCOL = '62f6a771ae66f800453d30130c1cd62e498d8b2827e42f29013491f976d06c82'
CASES = ('uniform', 'collar')
H = F(1, 4)
RADIUS = F(1, 8)
COLLAR_RADIUS = F(9, 64)
COLLAR = {(i, j, 2) for i, j in ((-1, 0), (1, 0), (0, -1), (0, 1))}
BASE, COLLAR_CONTACT, MID, BARE_CONTACT, INTERLAYER, FULL = map(
    F, ('3/32', '7/64', '15/128', '1/8', '17/128', '5/32')
)
PROBES = (BASE, COLLAR_CONTACT, MID, BARE_CONTACT, INTERLAYER, FULL)
CHECKED_PROBES = (BASE, MID, INTERLAYER)
ANCHORS = {'lower': point((0, 0, 0)), 'interlayer': point((0, 0, H / 2))}
TIP = point((0, 0, 2 * H))


def fixture(case: str) -> Model:
    """Build the same atomic-center box and source IDs for both well mouths."""
    if (
        case not in CASES
        or sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL
    ):
        raise ValueError('Unknown well case or changed protocol')
    sites = product(range(-2, 3), range(-2, 3), range(-1, 3))
    atoms = tuple(
        Atom(
            i,
            point([v * H for v in site]),
            COLLAR_RADIUS if case == 'collar' and site in COLLAR else RADIUS,
        )
        for i, site in enumerate(sites)
        if site not in ((0, 0, 0), (0, 0, 1), (0, 0, 2))
    )
    box = Box(point((-2 * H, -2 * H, -H)), point((2 * H, 2 * H, 2 * H)))
    if not set(box.vertices) <= {atom.center for atom in atoms}:
        raise ValueError('The lattice corners must support the claimed hull')
    return Model(
        atoms,
        BASE,
        box,
        record_digest([PROTOCOL, case]),
        interpretation='received_binary64_nm',
    )


def anchor_reference(model: Model, case: str, position: Point) -> dict:
    """Use exact ball tests, the straight path and the analytic hull cover."""
    contact = H - (COLLAR_RADIUS if case == 'collar' else RADIUS)
    margin = min(
        _squared(position, a.center) - (a.radius + model.probe) ** 2
        for a in model.atoms
    )
    if margin <= 0:
        return dict(access='excluded', fit='contact' if margin == 0 else 'overlap')
    if model.probe < contact:
        if not segment_is_free(model, position, TIP):
            raise ArithmeticError('The registered axial path is not free')
        return dict(access='open', fit='free', proof='axial_path')
    if (RADIUS + model.probe) ** 2 <= H**2 / 2:
        raise ArithmeticError('The expanded atoms do not cover the complete tiles')
    return dict(access='enclosed', fit='free', proof='covered_hull')


def _fit_interval(position: Point) -> tuple[F, F]:
    squared = H**2 + position[2] ** 2
    distance = _sqrt(squared, 96)
    return distance.lower - RADIUS, distance.upper - RADIUS


def _bounds(interval, unit: str) -> tuple[F, F]:
    lo, hi = interval
    return F(puw.get_value(lo, to_unit=unit)), F(puw.get_value(hi, to_unit=unit))


def _overlap(a: tuple[F, F], b: list[str]) -> bool:
    lo, hi = map(F, b)
    return max(a[0], lo) <= min(a[1], hi)


def _observe_anchors(parent, source: Model, case: str, backend: str) -> dict:
    profiles = {}
    for name, xyz in ANCHORS.items():
        view = parent.get_probe_access_profile(
            puw.quantity(list(xyz), 'nm'),
            probe_radii=puw.quantity(list(PROBES), 'nm'),
            backend=backend,
        )
        lo, hi = _bounds(view['fit_limit_interval'], 'nm')
        exact = _fit_interval(xyz)
        if lo > exact[0] or hi < exact[1]:
            raise ArithmeticError(
                'Public fit bounds fail to enclose the independent clearance'
            )
        rows = []
        for probe, sample in zip(PROBES, view['samples'], strict=True):
            expected = anchor_reference(replace(source, probe=probe), case, xyz)
            openings = sample['openings']
            count = 1 if expected['access'] == 'open' else 0
            if (
                (sample['access'], sample['fit'])
                != (expected['access'], expected['fit'])
                or (len(openings) if openings is not None else 0) != count
                or (sample['component_id'] is not None) != (expected['fit'] == 'free')
            ):
                raise ArithmeticError(
                    f'Public fit or opening disagrees for {case} at {probe}, {name}'
                )
            rows.append(
                dict(
                    probe_nm=str(probe),
                    result_key=sample['result_key'],
                    access=sample['access'],
                    fit=sample['fit'],
                    parent_id=sample['feature_id'],
                    parent_type=sample['feature_type'],
                    opening_ids=list(openings) if openings is not None else None,
                    mouth_ids=[row['mouth_id'] for row in openings.values()]
                    if openings is not None
                    else None,
                    region_ids=sample['region_ids'],
                    from_capture=sample['from_capture'],
                )
            )
        interval = view['enclosed_interval']
        profiles[name] = dict(
            anchor_nm=view['position_nm'],
            mesh_key=view['mesh_key'],
            fit_limit_nm=list(map(str, (lo, hi))),
            escape_status=view['escape']['status'],
            enclosed_interval_nm=list(map(str, _bounds(interval, 'nm')))
            if interval
            else None,
            samples=rows,
        )
    return profiles


def build_network(source: Model) -> DelaunayFlowNetwork:
    """Build the common substrate from the exact benchmark coordinates and radii."""
    return DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity([[float(x) for x in a.center] for a in source.atoms], 'nm'),
        puw.quantity([float(a.radius) for a in source.atoms], 'nm'),
        atom_indices=[a.source_id for a in source.atoms],
    )


def _observe_captures(source: Model, case: str, checks: dict, backend: str) -> dict:
    network = build_network(source)
    captures = []
    profiles = {}
    for probe in (*CHECKED_PROBES, FULL):
        query = DFNDQuery(
            probe_radius=float(probe),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        )
        raw = network.get_topography(
            query=query, min_size=0, backend=backend, workers=1
        )
        topo = _topography_from_dfnd_result(None, network, raw)
        data = getattr(topo, 'dfnd')
        state = _state(topo, raw)
        before = topo.to_records()
        if probe == FULL:
            if (
                before
                or data.dfn.region_graph['components']
                or (RADIUS + probe) ** 2 <= F(5, 4) * H**2
            ):
                raise ArithmeticError('The full-exclusion control was not dry')
            captures.append(dict(probe_nm=str(probe), state=state, parents=[]))
            continue
        if probe == BASE:
            profiles = _observe_anchors(topo, source, case, backend)

        ref, checked = checks[probe]
        assignment: dict = {}
        witnesses = _incidence(data.dfn.region_graph, checked, assignment=assignment)
        parents = []
        for feature in topo.values():
            if feature.feature_type == 'mouth':
                continue
            own = topo.get_feature_depth_profile(feature.feature_id)
            labels = {assignment['regions'][str(rid)] for rid in own['regions']}
            (label,) = labels
            physical = own['openings']
            areas = topo.get_feature_opening_areas(feature.feature_id)
            if set(areas['openings']) != set(physical) or len(physical) != len(
                ref['incidence'][str(label)]
            ):
                raise ArithmeticError(
                    'Public openings disagree with the independent component'
                )
            area = _bounds(areas['interval'], 'nm**2')
            if (area[0] > 0) != bool(physical):
                raise ArithmeticError(
                    'The public opening area contradicts its ownership'
                )
            row = dict(
                feature_id=feature.feature_id,
                type=feature.feature_type,
                reference_region=label,
                openings={
                    oid: opening['mouth_id'] for oid, opening in physical.items()
                },
                opening_area_nm2=list(map(str, area)),
            )
            if probe == MID:
                volume = topo.get_feature_center_volume(feature.feature_id)
                bounds = _bounds(volume['interval'], 'nm**3')
                value = next(
                    r['volume_nm3'] for r in ref['components'] if r['id'] == label
                )
                if volume['status'] != 'bounded' or not _overlap(bounds, value):
                    raise ArithmeticError(
                        'The public volume disagrees with the all-atom enclosure'
                    )
                row['volume_nm3'] = list(map(str, bounds))
            parents.append(row)
        if (
            {str(p['reference_region']) for p in parents} != set(ref['incidence'])
            or len(parents) != ref['regions']
            or topo.to_records() != before
        ):
            raise ArithmeticError(
                'The public feature registry differs from the checked partition'
            )
        captures.append(
            dict(
                probe_nm=str(probe),
                state=state,
                checked_incidence=witnesses,
                parents=parents,
            )
        )
    return dict(anchors=profiles, captures=captures)


def study(case: str, backends: tuple[str, ...]) -> dict:
    """Verify the independent geometry and public feature readback at matched inputs."""
    start = perf_counter()
    source = fixture(case)
    checks = {
        probe: _measure_with_context(
            replace(source, probe=probe),
            ANCHORS,
            VolumeRequest(absolute_nm3=F(1, 10**9)) if probe == MID else None,
        )
        for probe in CHECKED_PROBES
    }
    reference_seconds = perf_counter() - start
    start = perf_counter()
    observed = [
        _observe_captures(source, case, checks, backend) for backend in backends
    ]
    if any(row != observed[0] for row in observed[1:]):
        raise ArithmeticError('Native backends disagree on the captured well profiles')
    return dict(
        schema='topomt.benchlab.well-collar/1',
        case=case,
        protocol_sha256=PROTOCOL,
        backends=list(backends),
        source_sha256=source.source_sha256,
        analytic_closure_nm=str(H - (COLLAR_RADIUS if case == 'collar' else RADIUS)),
        reference={str(probe): ref for probe, (ref, _) in checks.items()},
        **observed[0],
        seconds=dict(reference=reference_seconds, dfnd=perf_counter() - start),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path)
    args = parser.parse_args()
    extension = _load_extension(args.rust_library) if args.rust_library else None
    backends = ('python', 'rust') if extension is not None else ('python',)
    with (
        patch.object(region_graph, '_load_installed_extension', lambda: extension)
        if extension is not None
        else nullcontext()
    ):
        _write(args.output, study(args.case, backends))
