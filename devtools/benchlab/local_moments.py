"""Replay the signed-moment protocol on separated gates and paired throats."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from functools import reduce
from hashlib import sha256
from pathlib import Path
from time import perf_counter

import topomt as tpm
from devtools.benchlab import moment_bounds as bounds
from devtools.benchlab import moment_flux as flux
from devtools.benchlab import region_transfer as transfer
from devtools.benchlab import regional_moments as regional
from devtools.benchlab import throat_volumes as tube
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.catalog_topology import _received_model
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import native_data
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify._interval import _Interval
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

PROTOCOL = 'cc81d33850ce4ebdf6c4c55d71fe77167d9972bbb49cd010cf8461db7313e78c'
GATES = '039097713a54df7715d2ecc067923e40b737ebfef56b8b8288369cb730539080'
THROAT = '117ab97250e591b974397cc1aceec56a99e8c099f5fc44f9985023dc687d9b14'
COARSE = F(1, 100)


def _store(row):
    return [[str(v.lower), str(v.upper)] for v in row]


def _load(row):
    return tuple(_Interval(*map(F, pair)) for pair in row)


def gate_inputs() -> dict:
    """Rebuild both strict graphs and bind their frozen gate and hull checks."""
    frozen = _read(transfer.CASE / 'region_transfer_results_v1.json.gz', GATES)
    if sha256(transfer.gates.PDB.read_bytes()).hexdigest() != transfer.PDB:
        raise ValueError('Changed gate PDB')
    base = tpm.get_topography(
        str(transfer.gates.PDB),
        method='dfnd',
        connectivity_policy='shared_faces',
        probe_radius=puw.quantity(1.0, 'angstroms'),
        min_size=0,
        backend='python',
        workers=1,
    ).dfnd
    closed = base.at_probe(
        puw.quantity(1.4, 'angstroms'), backend='python', workers=1, min_size=0
    )
    inputs = {}
    for k, i, data, key in zip(
        ('open', 'closed'),
        (0, 2),
        (base, closed),
        frozen['gates']['direct']['keys'],
        strict=True,
    ):
        model = _received_model(data, transfer.PDB).with_center_hull()
        if (
            data.dfn.parameters['result_key'] != key
            or model.digest != frozen['gates']['checks'][i]['hull']['model_sha256']
        ):
            raise ValueError('Gate model or graph changed')
        inputs[k] = (model, data)
    return inputs


def _check_boxes(model, boxes):
    checks = {}
    for label, box in boxes.items():
        for depth in range(6, 11):
            result = bounds.subdivide(model, box, depth=depth)
            if (
                max(v.upper - v.lower for v in result.values) <= COARSE
                or result.truncated
            ):
                break
        bounds.require_width(result.values, COARSE)
        checks[label] = dict(
            depth=depth,
            visited=result.visited,
            uncertain=result.uncertain,
            truncated=result.truncated,
            values=_store(result.values),
        )
    return checks


def _sections(model, data, plane, *, checks=None):
    start = perf_counter()
    box = bounding_box(model)
    boxes = {
        'left': Box(box.lower, point((plane, *box.upper[1:]))),
        'right': Box(point((plane, *box.lower[1:])), box.upper),
    }
    if checks is None:
        checks = _check_boxes(model, boxes)
    middle = perf_counter()
    sections = {}
    for label, section in {'whole': None, **boxes}.items():
        total, nodes = regional.measure(model, data, section)
        sections[label] = dict(
            total=_store(total), nodes={str(i): _store(row) for i, row in nodes.items()}
        )
    result = dict(
        key=data.dfn.parameters['result_key'],
        model_sha256=model.digest,
        probe_nm=float(model.probe),
        plane_nm=str(plane),
        sections=sections,
        carriers={
            str(i): c['atom_indices']
            for c in data.dfn.region_graph['cells']
            for i in c['region_ids']
        },
    )
    result['crossing'] = reconcile(result, checks)
    print(
        len(model.atoms),
        float(model.probe),
        f'boxes {middle - start:.3f}s, flux and sums {perf_counter() - middle:.3f}s',
        flush=True,
    )
    return result, checks


def reconcile(row: dict, checks: dict) -> list[int]:
    """Recheck the raw vectors and return wet nodes with two positive pieces."""
    parts = row['sections']
    ids = row['carriers'].keys()
    totals = {}
    nodes = {}
    for label, section in parts.items():
        if section['nodes'].keys() != ids:
            raise ValueError('Inconsistent node IDs')
        rows = {i: _load(v) for i, v in section['nodes'].items()}
        total = _load(section['total'])
        summed = reduce(flux.add, rows.values(), bounds.ZERO)
        for entry in (total, summed, *rows.values()):
            bounds.require_width(entry, flux.LIMIT)
        for entry in rows.values():
            if entry != bounds.ZERO and entry[0].lower <= 0:
                raise ArithmeticError('Unresolved piece')
        if label != 'whole':
            check = _load(checks[label]['values'])
            bounds.require_width(check, COARSE)
            regional.common(total, summed, check)
        totals[label] = regional.common(total, summed)
        nodes[label] = rows

    def compare(values):
        combined = flux.add(values['left'], values['right'])
        bounds.require_width(combined, flux.LIMIT)
        regional.common(values['whole'], combined)

    compare(totals)
    crossing = []
    for i in ids:
        compare({k: v[i] for k, v in nodes.items()})
        if nodes['whole'][i][0].lower <= 0:
            raise ArithmeticError('Missing wet node')
        if all(nodes[k][i][0].lower > 0 for k in tube.SIDES):
            crossing.append(int(i))
    return sorted(crossing)


@attributed('dfnd', route='benchlab')
def gates() -> dict:
    """Follow the split of B and D in the six-carbon input."""
    results = {}
    for name, (model, data) in gate_inputs().items():
        row, checks = _sections(model, data, F(0))
        row['checks'] = checks
        if row['crossing'] != ([0, 3] if name == 'open' else []):
            raise ArithmeticError('Unexpected crossing at the gates')
        results[name] = row
    return results


def _compare_tube(row, prior):
    for name in ('model_sha256', 'key', 'carriers', 'crossing'):
        if row[name] != prior[name]:
            raise ValueError(f'Frozen throat {name} changed')
    for label, section in row['sections'].items():
        for i, values in section['nodes'].items():
            old = tube._interval(prior['nodes_nm3'][label][i])
            current = _load(values)
            tube.common(old, current[0])
            if old.upper == 0 and current != bounds.ZERO:
                raise ArithmeticError('Empty piece has nonzero moments')
        tube.common(
            tube._interval(prior['totals_nm3'][label]), _load(section['total'])[0]
        )


def _reconcile_meshes(rows, checks):
    result = {}
    for label in ('whole', 'left', 'right'):
        readings = []
        for row in rows.values():
            section = row['sections'][label]
            readings.append(_load(section['total']))
            readings.append(
                reduce(flux.add, map(_load, section['nodes'].values()), bounds.ZERO)
            )
        if label != 'whole':
            readings.append(_load(checks[label]['values']))
        result[label] = regional.common(*readings)
    regional.common(result['whole'], flux.add(result['left'], result['right']))
    return {k: _store(v) for k, v in result.items()}


@attributed('dfnd', route='benchlab')
def throat(name: str, stage: str) -> dict:
    """Measure two triangulations at the identical received probe."""
    old = _read(tube.CASE / 'throat_volumes_v1.json.gz', THROAT)['cases'][name]
    r = old['probes_nm'][stage]
    model = replace(tube.parent.fixture(name), probe=F(r))
    modified = replace(tube.ref.fixture(name), probe=F(r))
    tube.ref.central_cell(modified)
    if model.atoms != modified.atoms[:16] or model.domain != modified.domain:
        raise ValueError('Steric models differ')
    rows = {}
    checks = None
    for m in (model, modified):
        mesh = str(len(m.atoms))
        data = native_data(m, backend='python')
        row, checks = _sections(m, data, tube.PLANE, checks=checks)
        _compare_tube(row, old['meshes'][mesh]['states'][stage])
        rows[mesh] = row
    return dict(meshes=rows, checks=checks, agreement=_reconcile_meshes(rows, checks))


def run(name: str) -> dict:
    """Rebuild one complete archive from the registered controls."""
    protocol = (
        Path(__file__).resolve().parents[2] / 'devguide/DFND/local_moments_protocol.md'
    )
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Moment protocol changed')
    if name == 'separated_gates':
        source = GATES
        results = gates()
    else:
        source = THROAT
        results = {stage: throat(name, stage) for stage in tube.STATES}
    return dict(
        schema='topomt.benchlab.local-moments/1',
        case=name,
        protocol_sha256=PROTOCOL,
        prior_sha256=source,
        backend='python',
        origin_nm=[0, 0, 0],
        order=bounds.ORDER,
        unit_nm_powers=bounds.DEGREES,
        bits=flux.BITS,
        width_limit=str(flux.LIMIT),
        subdivision_limit=str(COARSE),
        results=results,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        'case', choices=['separated_gates', 'narrow_interval', 'throat_first']
    )
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, run(args.case))
