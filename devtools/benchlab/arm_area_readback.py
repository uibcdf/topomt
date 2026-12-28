"""Read connected portal areas on the parent used for all four Chamber extents."""

import argparse
from fractions import Fraction as F
from pathlib import Path
from unittest.mock import patch

from devtools.benchlab import arm_area_reference as ref
from devtools.benchlab import motif_qualification as capture
from devtools.benchlab import paired_apertures as paired
from devtools.benchlab import staggered_window as arms
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.rectangular_registration import _values, checked_bounds
from devtools.benchlab.rust_clipping import _load_extension
from topomt import pyunitwizard as puw
from topomt.dfnd import region_graph

REFERENCE = 'ba97362e3266d43906bd9a38ab11e7c8d7f9263d04c2a8d05420e0d640fe2de7'


def change(intervals: list) -> dict:
    """Measure the two changes in travel order without resolving overlaps."""
    areas = [tuple(map(F, row)) for row in intervals]
    if len(areas) != 3 or any(not 0 < a <= b for a, b in areas):
        raise ValueError('Require three positive area intervals in travel order')
    changes = []
    signs = []
    for (a, b), (c, d) in zip(areas, areas[1:]):
        lo, hi = c - b, d - a
        changes.append([str(lo), str(hi)])
        signs.append(int(lo > 0) - int(hi < 0))
    labels = {
        (-1, -1): 'decreasing',
        (-1, 1): 'minimum',
        (1, -1): 'maximum',
        (1, 1): 'increasing',
    }
    first, second = signs
    return dict(delta_nm2=changes, label=labels.get((first, second), 'unresolved'))


def station(topo, parent, x: F, outlet: int, expected: list) -> dict:
    """Verify the area and remaining original openings under both plane normals."""
    position = puw.quantity([x, 0, 0], 'nm')
    observations = []
    for sign in (1, -1):
        report = topo.get_feature_section_partition(
            parent.feature_id, position, (sign, 0, 0), include_portal_area=True
        )
        outlets = sorted(
            sorted(c['opening_ids']) for c in report['remaining_components']
        )
        portal = report['portals'].get(report['selected_portal'])
        if (
            report['status'] != 'separating'
            or report['position_nm'] != [str(x), '0', '0']
            or portal is None
            or portal['area_status'] != 'bounded'
            or outlets != sorted([[outlet], sorted({1, 2, 3, 4} - {outlet})])
        ):
            raise ArithmeticError(f'Unverified crossing or outlet at {x} nm')
        areas = checked_bounds(_values(portal['area_interval'], 'nm**2'), expected, 12)
        observations.append(dict(area_nm2=areas, outlets=outlets))
    if observations[0] != observations[1]:
        raise ArithmeticError(f'Normal-dependent crossing at {x} nm')
    return observations[0]


def profile(stations: dict) -> list[dict]:
    """Read each ordered triplet from both ends of the same arm."""
    result = []
    for x, step in ref.comparisons():
        values = [stations[str(t)]['area_nm2'] for t in (x - step, x, x + step)]
        forward, reverse = change(values), change(values[::-1])
        if reverse['delta_nm2'] != [
            [str(-F(hi)), str(-F(lo))] for lo, hi in reversed(forward['delta_nm2'])
        ]:
            raise ArithmeticError('Inconsistent change on reversing travel')
        result.append(
            dict(x_nm=str(x), step_nm=str(step), forward=forward, reverse=reverse)
        )
    return result


def _offsets(phases: dict, stations: dict, label: str) -> dict:
    """Match the three neighboring stations to consecutive earlier search windows."""
    matched = {}
    for offset, rows in phases.items():
        indices = []
        for x in (arms.CENTER - ref.H, arms.CENTER, arms.CENTER + ref.H):
            (index,) = [
                i
                for i, row in enumerate(rows)
                if any(F(a) <= x <= F(b) for a, b in row['possible_nm'])
            ]
            indices.append(index)
            a, b = map(F, rows[index]['area_nm2'])
            c, d = map(F, stations[str(x)]['area_nm2'])
            if max(a, c) > min(b, d):
                raise ArithmeticError('Disjoint window and station area intervals')
        left, center, right = indices
        if left + 1 != center or center + 1 != right:
            raise ArithmeticError('Nonconsecutive search windows')
        verdict = arms.contraction(rows, center)
        if verdict != rows[center]['contraction'] or (label, verdict) not in {
            ('decreasing', 'supported'),
            ('minimum', 'excluded'),
        }:
            raise ArithmeticError(
                'The long step disagrees with the earlier contraction test'
            )
        matched[offset] = dict(window_indices=indices, contraction=verdict)
    return matched


def _evaluate(source, backend, reference, phases, prior, core):
    topo, raw, (parent,), _ = capture._capture(source, backend)
    before = capture._state(topo, raw), topo.to_records()
    stations = {
        x: station(
            topo, parent, F(x), prior['original_mouths']['turned'], row['area_nm2']
        )
        for x, row in reference.items()
    }
    reports = profile(stations)
    for obs, model in zip(reports, profile(reference), strict=True):
        for direction in ('forward', 'reverse'):
            if obs[direction]['label'] != model[direction]['label']:
                raise ArithmeticError(
                    'Different directions in source and captured areas'
                )
    (wide,) = [row for row in reports if F(row['step_nm']) == ref.H]
    offsets = _offsets(phases, stations, wide['forward']['label'])
    extents = paired._captured_extents(
        topo,
        raw,
        [parent],
        backend,
        core,
        arms.stations(arms.original.reference_box()),
        prior,
        include_sections=True,
    )
    if extents not in prior['public_chamber'] or before != (
        capture._state(topo, raw),
        topo.to_records(),
    ):
        raise ArithmeticError(
            'The graph, registered features or Chamber alternatives changed'
        )
    state = before[0]
    return dict(
        stations=stations,
        changes=reports,
        search_offsets=offsets,
        public_chamber=extents,
        graph={k: state[k] for k in ('wet_key', 'dry_key', 'result_key')},
    )


def evaluate(library: Path) -> dict:
    """Require both strict backends and unchanged public extents on each arm."""
    reference = _read(ref.CASE / 'arm_area_reference_v1.json.gz', REFERENCE)
    search = _read(
        ref.CASE / 'staggered_window_predictions_v1.json.gz', arms.PREDICTION_SHA
    )
    sources, paths = arms.arms()
    direction = [list(map(str, p)) for p in paths['turned'][:2]]
    if (
        reference['protocol_sha256'] != ref.PROTOCOL
        or direction != reference['direction_nm']
        or direction != search['direction_nm']
    ):
        raise ValueError('Different protocol or travel direction')
    extension = _load_extension(library)
    cases = {}
    for name, source in sources.items():
        prior = _read(
            ref.CASE / f'staggered_window_{name}_v1.json.gz', arms.CHECKS[name]
        )
        model = reference['cases'][name]
        earlier = search['cases'][name]
        if (
            prior['prediction_sha256'] != arms.PREDICTION_SHA
            or any(r['source_sha256'] != source.digest for r in (model, earlier, prior))
            or any(r['probe_nm'] != str(source.probe) for r in (model, earlier))
        ):
            raise ValueError('Mismatched source or probe')
        results = {}
        for backend, provider in (('python', None), ('rust', extension)):
            # Keep the public readers' automatic point location on the capture backend.
            with patch.object(
                region_graph, '_load_installed_extension', return_value=provider
            ):
                results[backend] = _evaluate(
                    source,
                    backend,
                    model['stations'],
                    earlier['phases'],
                    prior,
                    paths['turned'][0],
                )
        for field in ('stations', 'changes', 'search_offsets'):
            if results['python'][field] != results['rust'][field]:
                raise ArithmeticError(f'Backend disagreement in {field}')
        cases[name] = dict(
            source_sha256=source.digest,
            probe_nm=str(source.probe),
            extents_sha256=arms.CHECKS[name],
            results=results,
        )
    return dict(
        schema='topomt.benchlab.arm-area/1',
        reference_sha256=REFERENCE,
        predictions_sha256=arms.PREDICTION_SHA,
        direction_nm=direction,
        normals=[[1, 0, 0], [-1, 0, 0]],
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path to preserve the frozen evidence')
    _write(args.output, evaluate(args.rust_library))
