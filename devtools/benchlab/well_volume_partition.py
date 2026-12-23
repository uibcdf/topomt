"""Partition the original wet feature volume using witnessed reprobe ancestry."""

import argparse
from collections.abc import Iterable, Mapping
from contextlib import nullcontext
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from time import perf_counter
from typing import Any, Literal
from unittest.mock import patch

from devtools.benchlab import well_collar as wells
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.nonaxial_window_selection import _interval
from devtools.benchlab.probe_radius_tree import probe_radius_tree
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.wet_feature_baseline import _incidence
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.volume_request import VolumeRequest
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery, region_graph
from topomt.dfnd.api import _topography_from_dfnd_result

PROTOCOL = '5becdff0094d2c77864d6f4165871575f40fed465262b4d6046690a5424b928f'
LATER = F(19, 128)
PROBES = (wells.BASE, wells.MID, wells.INTERLAYER, LATER, wells.FULL)
ANCHORS = {**wells.ANCHORS, 'upper': point((0, 0, F(3, 8)))}
SELECTIONS = (
    ('initial_pocket', wells.BASE, 'lower'),
    ('upper_void', wells.INTERLAYER, 'upper'),
)
Bounds = tuple[F, F]


def descendant_ids(tree: dict, root_key: str, root: int) -> dict[str, set[int]]:
    """Follow one selected component through complete adjacent inclusions."""
    levels = tree['levels']
    keys = [level['result_key'] for level in levels]
    if len(keys) != len(set(keys)) or root_key not in keys:
        raise ValueError('The selected root needs an unambiguous captured result key')
    index = keys.index(root_key)
    if root not in {comp['id'] for comp in levels[index]['regions']}:
        raise ValueError('The selected component is absent at its root radius')
    selected = {root}
    descendants = {root_key: selected}
    for i in range(index - 1, -1, -1):
        interval = tree['intervals'][i]
        links = interval['regions']['links']
        higher = {comp['id'] for comp in levels[i]['regions']}
        lower = {comp['id'] for comp in levels[i + 1]['regions']}
        if (
            (interval['larger_result_key'], interval['smaller_result_key'])
            != (keys[i], keys[i + 1])
            or not interval['regions']['complete']
            or len(links) != len(higher)
            or {link['larger_id'] for link in links} != higher
            or not {link['smaller_id'] for link in links} <= lower
        ):
            raise ValueError('Incomplete or incompatible component inclusion evidence')
        selected = {
            link['larger_id'] for link in links if link['smaller_id'] in selected
        }
        descendants[keys[i]] = selected
    return descendants


def _sum(bounds: Iterable[Bounds]) -> Bounds:
    lower = upper = F(0)
    for lo, hi in bounds:
        lower += lo
        upper += hi
    return lower, upper


def _subtract(base: Bounds, surviving: Bounds) -> Bounds:
    if base[1] < surviving[0]:
        raise ArithmeticError('Descendant fit volume exceeds the original support')
    return max(F(0), base[0] - surviving[1]), base[1] - surviving[0]


def _contains_same_volume(a: Bounds, b: Bounds) -> bool:
    return max(a[0], b[0]) <= min(a[1], b[1]) and ((a[1] == 0) == (b[1] == 0))


def _verified_bounds(record: Mapping[str, Any]) -> Bounds:
    bounds = wells._bounds(record['interval'], 'nm**3')
    if (
        bounds == (0, 0)
        and record['status'] == 'exact'
        or 0 < bounds[0] <= bounds[1]
        and bounds[1] - bounds[0] <= F(1, 10**12)
        and record['status'] == 'bounded'
    ):
        return bounds
    raise ArithmeticError('The public center-volume bounds remain unresolved')


def _fraction(volume: Bounds, base: Bounds) -> Bounds:
    if base[0] <= 0:
        raise ArithmeticError('The starting support needs a positive volume bound')
    return volume[0] / base[1], min(F(1), volume[1] / base[0])


def _check_reference(source: Model) -> dict:
    checks = {}
    for radius in PROBES:
        ref, checked = _measure_with_context(
            replace(source, probe=radius),
            ANCHORS,
            VolumeRequest(absolute_nm3=F(1, 10**9)) if radius != wells.FULL else None,
        )
        if radius == wells.FULL:
            if ref['regions'] or ref['openings']:
                raise ArithmeticError(
                    'The independently covered hull still contains a free center'
                )
            ref.update(volume_nm3=['0', '0'], components=[])
        checks[radius] = (ref, checked)
    return checks


def _capture_balances(
    source: Model, checks: dict, backend: Literal['python', 'rust'], *, anchors: dict
) -> tuple[dict, dict]:
    network = wells.build_network(source)
    radii = sorted(checks)
    captures = {}
    for radius in radii:
        query = DFNDQuery(
            probe_radius=float(radius),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        )
        raw = network.get_topography(
            query=query, min_size=0, backend=backend, workers=1
        )
        topo = _topography_from_dfnd_result(None, network, raw)
        data = getattr(topo, 'dfnd')
        if radius == radii[0]:
            base = data
        ref, checked = checks[radius]
        assignment: dict = {}
        incidence = _incidence(data.dfn.region_graph, checked, assignment=assignment)
        before = topo.to_records()
        balance = topo.get_center_volume_balance()
        volumes = {row['id']: row['volume_nm3'] for row in ref['components']}
        seen = set()
        by_component = {}
        for cid, row in balance['components'].items():
            (label,) = {assignment['regions'][str(rid)] for rid in row['region_ids']}
            value = _verified_bounds(row)
            expected = _interval(volumes[label])
            if (
                label in seen
                or not _contains_same_volume(value, expected)
                or bool(row['opening_ids']) != bool(ref['incidence'][str(label)])
                or row['feature_id'] is None
            ):
                raise ArithmeticError(
                    'The measured component or opening ownership disagrees with its reference'
                )
            seen.add(label)
            by_component[cid] = dict(
                feature_id=row['feature_id'],
                component_key=row['component_key'],
                opening_ids=row['opening_ids'],
                volume_nm3=list(map(str, value)),
                reference_id=label,
                reference_nm3=volumes[label],
            )
        fit = _verified_bounds(balance['fit'])
        if (
            seen != set(volumes)
            or not _contains_same_volume(fit, _interval(ref['volume_nm3']))
            or topo.to_records() != before
        ):
            raise ArithmeticError(
                'The measured center volume does not reconcile with the closed support'
            )
        captures[balance['result_key']] = dict(
            state=_state(topo, raw),
            witnesses=incidence,
            mesh_key=balance['mesh_key'],
            components=by_component,
            fit_nm3=list(map(str, fit)),
        )
    tree = probe_radius_tree(
        base,
        puw.quantity(radii, 'nm'),
        anchors={name: puw.quantity(list(p), 'nm') for name, p in anchors.items()},
        backend=backend,
    )
    return captures, tree


def _partition(tree: dict, captures: dict, checks: dict, start: F, anchor: str) -> dict:
    levels = {F(cut['probe_radius_nm']): cut for cut in tree['levels']}
    root_level = levels[start]
    root = root_level['anchors'][anchor]['component_id']
    root_key = root_level['result_key']
    root_record = captures[root_key]['components'][root]
    base = _interval(root_record['volume_nm3'])
    ref_base = _interval(root_record['reference_nm3'])
    selected = descendant_ids(tree, root_key, root)
    proof = checks[start][1]
    rows = []
    for radius in sorted(r for r in levels if r >= start):
        level = levels[radius]
        key = level['result_key']
        members = selected[key]
        if not members <= captures[key]['components'].keys():
            raise ArithmeticError('A descendant has no public volume measurement')
        if radius > start:
            anchors = {
                str(row['id']): point(list(map(F, row['witness_nm'])))
                for row in level['regions']
            }
            locations = proof.query_anchors(anchors=anchors, pairs=[])['locations']
            reference_members = {
                int(cid)
                for cid, row in locations.items()
                if row['region_id'] == root_record['reference_id']
            }
            if reference_members != members or any(
                row['point_state'] != 'free' for row in locations.values()
            ):
                raise ArithmeticError(
                    'The original owner of a surviving witness disagrees with independent topology'
                )
        components = [captures[key]['components'][cid] for cid in sorted(members)]
        totals = {}
        for field, initial in (('volume_nm3', base), ('reference_nm3', ref_base)):
            ocean = _sum(
                _interval(item[field]) for item in components if item['opening_ids']
            )
            enclosed = _sum(
                _interval(item[field]) for item in components if not item['opening_ids']
            )
            lost = (
                (F(0), F(0))
                if radius == start
                else _subtract(initial, _sum((ocean, enclosed)))
            )
            totals[field] = dict(open=ocean, enclosed=enclosed, lost_fit=lost)
        blocks, reference = totals['volume_nm3'], totals['reference_nm3']
        if any(
            not _contains_same_volume(blocks[k], reference[k]) for k in blocks
        ) or not _contains_same_volume(_sum(blocks.values()), base):
            raise ArithmeticError(
                'The selected support partition disagrees with the independent volumes'
            )
        rows.append(
            dict(
                probe_nm=str(radius),
                result_key=key,
                components=components,
                volume_nm3={k: list(map(str, v)) for k, v in blocks.items()},
                reference_nm3={k: list(map(str, v)) for k, v in reference.items()},
                starting_fraction={
                    k: list(map(str, _fraction(v, base))) for k, v in blocks.items()
                },
            )
        )
    return dict(
        root_probe_nm=str(start),
        root_result_key=root_key,
        root_feature_id=root_record['feature_id'],
        root_component_key=root_record['component_key'],
        root_volume_nm3=list(map(str, base)),
        cuts=rows,
    )


def study(case: str, backends: tuple[Literal['python', 'rust'], ...]) -> dict:
    """Measure one selected starting pocket and one independently tracked void."""
    if (
        sha256((wells.CASE / 'volume_partition_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Changed well-volume partition protocol')
    start = perf_counter()
    source = wells.fixture(case)
    checks = _check_reference(source)
    ref_seconds = perf_counter() - start
    start = perf_counter()
    observations = []
    for backend in backends:
        captures, tree = _capture_balances(source, checks, backend, anchors=ANCHORS)
        selections = {
            name: _partition(tree, captures, checks, radius, anchor)
            for name, radius, anchor in SELECTIONS
        }
        observations.append(dict(captures=captures, selections=selections))
    if any(row != observations[0] for row in observations[1:]):
        raise ArithmeticError(
            'The strict backends disagree on the selected volume partitions'
        )
    return dict(
        schema='topomt.benchlab.well-volume-partition/1',
        case=case,
        protocol_sha256=PROTOCOL,
        backends=list(backends),
        reference={str(radius): ref for radius, (ref, _) in checks.items()},
        seconds=dict(reference=ref_seconds, dfnd=perf_counter() - start),
        **observations[0],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=wells.CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path)
    args = parser.parse_args()
    extension = _load_extension(args.rust_library) if args.rust_library else None
    backends: tuple[Literal['python', 'rust'], ...] = (
        ('python', 'rust') if extension is not None else ('python',)
    )
    with (
        patch.object(region_graph, '_load_installed_extension', lambda: extension)
        if extension is not None
        else nullcontext()
    ):
        _write(args.output, study(args.case, backends))
