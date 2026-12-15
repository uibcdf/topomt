"""Resolve the last traversable toroidal probe and test a DFN-only proposal."""

import argparse
from collections import Counter
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import groupby
from math import inf, nextafter, sqrt
from pathlib import Path

import topomt as tpm
from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab import helical_paths as paths
from devtools.benchlab import toroidal_circuit as circuit
from devtools.benchlab import toroidal_dfn as native
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.centering_study import _path
from devtools.benchlab.geometric_votes import _write
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

PROTOCOL = '3b101c439d2aa1393603a3e2fb6c76c58a91bce4318d30abd3b0ca71a1a5a144'
NATIVE = 'b8e5c7496e476588b11541022054869e2bb1368baf43a9c1d0f77325a8034f18'


def bracket(radius: F, d2: F) -> tuple[float, float]:
    """Bracket a strictly positive critical radius in binary64 nm."""
    if radius < 0 or radius**2 >= d2:
        raise ValueError('Expected a positive critical probe radius')
    x = sqrt(float(d2)) - float(radius)
    # Bound the correction even for a badly cancelled floating estimate.
    for _ in range(16):
        y = nextafter(x, inf)
        if (F(x) + radius) ** 2 >= d2:
            x = nextafter(x, -inf)
        elif (F(y) + radius) ** 2 < d2:
            x = y
        else:
            return x, y
    raise ArithmeticError('Unresolved probe bracket')


def filtered(graph: dict, blocked: list) -> tuple[dict, list | None]:
    """Search the subset of clear chords solely to propose a physical circuit."""
    coords = {n['id']: native._point(n) for n in graph['nodes']}
    coords.update({-1 - p['id']: native._point(p) for p in graph['patches']})
    skip = set(map(tuple, blocked))
    links = []
    for p in graph['patches']:
        j = -1 - p['id']
        for i in p['region_ids']:
            if (i, j) in skip:
                continue
            step = paths._crossing(coords[i], coords[j])
            if step is None:
                raise ArithmeticError('Unexpected axis crossing')
            links.append((i, j, step))
    record = circuit.inventory(coords, links)
    if not record['loops']:
        return record, None
    (loop,) = record['loops']
    return record, [v for v, _ in groupby(coords[i] for i in loop)]


def _proposal(model, profile):
    saved = _read(circuit.CASE / 'circuit_dfn_v1.json.gz', NATIVE)['profiles'][0]
    data = getattr(
        catalog.run(circuit.NAME, profile['probe_angstroms'], backend='python'), 'dfnd'
    )
    sites = paths.Sites(model)
    graph = data.dfn.region_graph
    row = native.search(sites, graph)
    if data.dfn.parameters['result_key'] != saved['key'] or row != saved['search']:
        raise ArithmeticError('Changed original winding experiment')
    subset, path = filtered(graph, row['blocked'])
    if path is None:
        raise ValueError('No straight-chord witness')
    original = circuit.check_loop(sites, path)
    trial = paths.shorten(sites, path, F(original['d2_nm2']))
    final = circuit.check_loop(sites, trial)
    trace = native.receiving.passage(model, data, trial, enclosed_cycle=True)
    if trace['component'] != saved['passage']['component']:
        raise ArithmeticError('Different void for the native proposal')
    return dict(subset=subset, original=original, selected=final, passage=trace)


def _query(model):
    results = []
    for backend in ('python', 'rust'):
        topo = tpm.get_topography(
            str(catalog.PDBS[circuit.NAME]),
            method='dfnd',
            probe_radius=puw.quantity(float(model.probe), 'nm'),
            backend=backend,
            connectivity_policy='shared_faces',
            min_size=0,
            workers=1,
        )
        data = getattr(topo, 'dfnd')
        native.receiving.route._check_model(data, model)
        graph = data.dfn.region_graph
        profile = native.search(paths.Sites(model), graph)
        families = dict(catalog._check_public(topo, graph))
        print(
            backend,
            float(model.probe).hex(),
            families,
            'rank',
            profile['inventory']['rank'],
            'owners',
            profile['owners'],
            'axis',
            profile['axis_components'],
            flush=True,
        )
        results.append((data, profile, families))
    (first, row, families), (second, other, public) = results
    if (
        first.dfn.region_graph != second.dfn.region_graph
        or row != other
        or families != public
    ):
        raise ArithmeticError('Different backend results')
    return first, dict(
        probe_nm=str(model.probe),
        key=first.dfn.parameters['result_key'],
        search=row,
        public=families,
    )


def _supports(data):
    graph = data.dfn.region_graph
    return {
        key: Counter(
            tuple(sorted(g['atom_indices']))
            for g in graph[key]
            for _ in range(len(g['region_ids']) if key == 'cells' else 1)
        )
        for key in ('cells', 'patches')
    }


@attributed('dfnd', route='benchlab')
def replay() -> dict:
    """Check whether winding changes between adjacent probes with fixed atoms."""
    if (
        sha256((circuit.CASE / 'threshold_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Changed threshold experiment')
    receipt, (model, _) = circuit.inputs()
    trial = _proposal(model, receipt['profiles'][0])
    saved = native.geometry()
    probes = bracket(model.atoms[0].radius, F(saved['bound']['d2_nm2']))
    models = [replace(model, probe=F(x)) for x in probes]
    (before, low), (after, high) = map(_query, models)
    if (
        low['search']['windings'] != [1]
        or high['search']['windings']
        or any(row['search']['axis_components'] for row in (low, high))
    ):
        raise ArithmeticError('Review the winding transition')
    trace = native.receiving.passage(
        models[0], before, _path(saved['selected']), enclosed_cycle=True
    )
    if low['search']['owners'] != [trace['component']]:
        raise ArithmeticError('Inconsistent loop assignment')
    left, right = _supports(before), _supports(after)
    return dict(
        schema='topomt.benchlab.toroidal-threshold/1',
        geometry_sha256=native.GEOMETRY,
        native_sha256=NATIVE,
        protocol_sha256=PROTOCOL,
        proposal=trial,
        profiles=[low, high],
        passage=trace,
        removed={k: sorted((left[k] - right[k]).elements()) for k in left},
        added={k: sorted((right[k] - left[k]).elements()) for k in left},
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, replay())
