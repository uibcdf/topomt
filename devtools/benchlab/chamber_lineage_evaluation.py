"""Reveal the independent spatial reference after the graph predictions are frozen."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.chamber_lineage import (
    LINEAGE_INPUT,
    LINEAGE_PROTOCOL,
    STATES,
    configuration,
    model_for,
)
from devtools.benchlab.four_window_chamber_reference import (
    CASE,
    REFERENCE_SHA,
    measure_model,
    registration,
    spec,
)
from devtools.benchlab.four_window_chamber_study import _agree, _score_bands
from devtools.benchlab.probe_access_volumes import measure_cut, native_data
from devtools.benchlab.unequal_necks import _bounds
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import contains, point_is_free
from topomt import pyunitwizard as puw

PREDICTIONS_SHA = '3d76551fcab6541640f6cb157026292b6716931995792b1a69794a35e97765d7'


def _read(name, digest):
    raw = (CASE / name).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f'Changed registered result: {name}')
    return json.loads(gzip.decompress(raw) if name.endswith('.gz') else raw)


def supplemental_reference() -> dict:
    """Certify the fourteen probes absent from the original two-state reference."""
    _read('lineage_predictions_v1.json.gz', PREDICTIONS_SHA)
    original = _read('reference_v1.json', REFERENCE_SHA)['profiles']
    radii = sorted(
        set(spec()['probe_radii_nm'] + configuration()['extra_probe_radii_nm'])
    )
    rows: dict[str, list[dict]] = {}
    for state in STATES:
        stored = {r['probe_nm'] for r in original.get(state, [])}
        rows[state] = []
        for r in radii:
            if r not in stored:
                rows[state].append(measure_model(model_for(state, r)))
    return dict(
        schema='topomt.benchlab.chamber-lineage-reference/1',
        unit='nm**3',
        parent_reference_sha256=REFERENCE_SHA,
        input_sha256=LINEAGE_INPUT,
        protocol_sha256=LINEAGE_PROTOCOL,
        frozen_predictions_sha256=PREDICTIONS_SHA,
        profiles=rows,
    )


def inside_components(
    model: Model, graph: dict, box: Box, *, central_openings: int
) -> list[int]:
    """Locate whole strict components when the independent box boundary is sealed."""
    if central_openings:
        raise ValueError('A free central boundary prevents classifying by one witness')
    points = {
        n['id']: point(list(map(Fraction, n['witness_nm']))) for n in graph['nodes']
    }
    if not all(point_is_free(model, p) for p in points.values()):
        raise ValueError('A native region witness is not strictly free')
    inside = []
    for component in graph['components']:
        sides = {contains(box, points[i]) for i in component['region_ids']}
        if len(sides) != 1:
            raise ValueError('A finite component crosses a certified closed boundary')
        if sides == {True}:
            inside.append(component['id'])
    return sorted(inside)


def _score_open(model, data, schedules, box, central):
    graph = data.dfn.region_graph
    bands = {}
    for name, schedule in schedules.items():
        selection = schedule['selection']
        if selection is not None:
            bands[name] = dict(
                selections={
                    k: dict(zones=[ids]) for k, ids in selection['supports'].items()
                }
            )
    _score_bands(
        model,
        graph,
        list(bands.values()),
        box,
        data.dfn.parameters['result_key'] + '/tetrahedra',
        central,
    )
    return {
        k: {n: row['scores'][0] for n, row in v['selections'].items()}
        for k, v in bands.items()
    }


def _sum_bounds(intervals):
    pairs = [tuple(map(Fraction, bounds)) for bounds in intervals]
    return _bounds(
        sum((lo for lo, _ in pairs), Fraction()),
        sum((hi for _, hi in pairs), Fraction()),
    )


def score(predicted: dict, references: dict, state: str) -> dict:
    """Compare frozen footprints, enclosed components and volumes against all atoms."""
    series = predicted['cuts']
    schedules = predicted['schedules']
    expected = {r['probe_nm']: r for r in references[state]}
    if len(expected) != len(references[state]) or set(expected) != {
        v['probe_nm'] for v in series
    }:
        raise ValueError('Missing or duplicated independent radius')
    box, _, _ = registration()
    model = model_for(state, series[0]['probe_nm'])
    base = native_data(model, backend='python')
    if predicted['open_model_sha256'] != model.digest:
        raise ValueError('Open graph and registered fixture differ')
    open_scores = _score_open(
        model, base, schedules, box, expected[series[0]['probe_nm']]['central']
    )
    selections = {
        name: {r['probe_nm']: r['chosen_ids'] for r in s['rows']}
        for name, s in schedules.items()
    }
    rows = []
    for cut in series:
        radius = cut['probe_nm']
        row = expected[radius]
        central, hull = row['central'], row['hull']
        model = model_for(state, radius)
        if (
            model.digest != hull['model_sha256']
            or replace(model, domain=box).digest != central['model_sha256']
        ):
            raise ValueError('Independent hull or central box and DFN inputs differ')
        data = (
            base
            if radius == series[0]['probe_nm']
            else base.at_probe(puw.quantity(radius, 'nm'), backend='python', workers=1)
        )
        if data.dfn.parameters['result_key'] != cut['result_key']:
            raise ValueError('The spatial evaluation received a different graph result')
        graph = data.dfn.region_graph
        assert graph is not None
        matches = (cut['components'], cut['openings']) == (
            hull['regions'],
            hull['openings'],
        ) and sorted(len(c['opening_ids']) for c in graph['components']) == sorted(
            map(len, hull['incidence'].values())
        )
        summary = dict(
            probe_nm=radius,
            hull_agrees=matches,
            central_count=central['regions'],
            central_volume_nm3=central['volume_nm3'],
            origin_free=central['locations']['center']['free'],
        )
        rows.append(summary)
        if central['openings'] or cut['openings']:
            if any(radius in s for s in selections.values()):
                raise ValueError('An allegedly sealed cut has an open boundary')
            continue
        inside = inside_components(
            model, graph, box, central_openings=central['openings']
        )
        native = measure_cut(data, model, section=box, backend='python')
        volumes = {i: _bounds(v.lower, v.upper) for i, v in native.by_region.items()}
        native_bounds = sorted(
            (volumes[i] for i in inside), key=lambda v: tuple(map(Fraction, v))
        )
        ref_bounds = sorted(
            (c['volume_nm3'] for c in central['components']),
            key=lambda v: tuple(map(Fraction, v)),
        )
        summary.update(
            inside_ids=inside,
            by_inside_id_nm3={i: volumes[i] for i in inside},
            central_volume_agrees=_agree(
                _bounds(native.fit.lower, native.fit.upper), central['volume_nm3']
            ),
            component_volumes_agree=len(native_bounds) == len(ref_bounds)
            and all(_agree(a, b) for a, b in zip(native_bounds, ref_bounds)),
        )
        summary['schedules'] = {}
        for name, selection in selections.items():
            if radius not in selection:
                continue
            chosen = set(selection[radius])
            missing = set(inside) - chosen
            extra = chosen - set(inside)
            full = measure_cut(data, model, backend='python').by_region if extra else {}
            summary['schedules'][name] = dict(
                chosen_ids=sorted(chosen),
                missing_ids=sorted(missing),
                extra_ids=sorted(extra),
                captured_nm3=_sum_bounds(
                    volumes[i] for i in chosen.intersection(inside)
                ),
                missed_nm3=_sum_bounds(volumes[i] for i in missing),
                excess_nm3=_sum_bounds(
                    _bounds(full[i].lower, full[i].upper) for i in extra
                ),
            )
    return dict(open_scores=open_scores, checks=rows)


def evaluate(supplement: Path) -> dict:
    """Join all certified profiles to the versioned blind predictions."""
    prediction = _read('lineage_predictions_v1.json.gz', PREDICTIONS_SHA)
    reference = _read('reference_v1.json', REFERENCE_SHA)
    raw = supplement.read_bytes()
    additional = json.loads(raw)
    if (
        additional['frozen_predictions_sha256'] != PREDICTIONS_SHA
        or additional['parent_reference_sha256'] != REFERENCE_SHA
        or additional['input_sha256'] != LINEAGE_INPUT
        or additional['protocol_sha256'] != LINEAGE_PROTOCOL
    ):
        raise ValueError('The supplemental reference belongs to another experiment')
    rows = {
        state: reference['profiles'].get(state, []) + additional['profiles'][state]
        for state in STATES
    }
    return dict(
        schema='topomt.benchlab.chamber-lineage-scores/1',
        unit='nm**3',
        predictions_sha256=PREDICTIONS_SHA,
        parent_reference_sha256=REFERENCE_SHA,
        supplemental_reference_sha256=sha256(raw).hexdigest(),
        states={s: score(prediction['states'][s], rows, s) for s in STATES},
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--score', type=Path, metavar='SUPPLEMENTAL_REFERENCE')
    args = parser.parse_args()
    result = supplemental_reference() if args.score is None else evaluate(args.score)
    args.output.write_text(json.dumps(result, sort_keys=True, indent=1) + '\n')
