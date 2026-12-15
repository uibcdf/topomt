"""Test winding on the strict DFN, then receive the geometric circuit."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from time import process_time

from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab import helical_paths as paths
from devtools.benchlab import helical_receiving as receiving
from devtools.benchlab import toroidal_circuit as circuit
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.centering_study import _path
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.shape_study import locate
from devtools.reference_validator.model import decode_point, point
from topomt._ackredit import attributed

PROTOCOL = 'cc8f707170dd209182d1fd8315dd5a1f5a7b741cfcc6a56a6faa7dabf8ef4c02'
GEOMETRY = 'ac5ad99f09aafe7293f87657f59e4dba81ce458f321e8bc6ec0929b227e56e85'


def geometry() -> dict:
    """Read the authenticated geometric result separately from the DFN search."""
    result = _read(circuit.CASE / 'circuit_v1.json.gz', GEOMETRY)
    if (
        result['protocol_sha256'] != circuit.PROTOCOL
        or result['reference_sha256'] != circuit.REFERENCE
        or result['length_unit'] != 'nm'
    ):
        raise ValueError('Changed winding geometry')
    return result


def misses_axis(vertices: list) -> bool:
    """Test whether the projected vertices fit in an open angular semicircle."""
    # Start at an extreme ray. Admit ties on that ray, never its antipode.
    for x, y, *_ in vertices:
        if all((x * v - y * u, x * u + y * v) > (0, 0) for u, v, *_ in vertices):
            return True
    return False


def _point(row):
    return point([F(x) for x in row['witness_nm']])


def search(sites, graph: dict) -> dict:
    """Lift signed crossings on native incidences without supplied anchors."""
    if graph['seams'] or graph['openings']:
        raise ValueError('Expected an enclosed graph without seams')
    nodes = {n['id']: n for n in graph['nodes']}
    centers = {a.source_id: a.center for a in sites.model.atoms}
    uncertain = {
        i
        for cell in graph['cells']
        if cell['region_ids']
        and not misses_axis([centers[j] for j in cell['atom_indices']])
        for i in cell['region_ids']
    }
    vertices = list(nodes)
    blocked = []
    unresolved = []
    edges = []
    for patch in graph['patches']:
        # Negative IDs distinguish patch vertices from region vertices.
        pid = -1 - patch['id']
        vertices.append(pid)
        a, b = patch['region_ids']
        if (
            nodes[a]['component_id'] != nodes[b]['component_id']
            or a == b
            or patch['on_hull']
        ):
            raise ValueError('Unexpected patch incidence')
        q = _point(patch)
        for i in (a, b):
            p = _point(nodes[i])
            if patch['id'] not in nodes[i]['patch_ids']:
                raise ValueError('Missing reverse incidence')
            if p != q and sites.limit(p, q, floor=sites.floor)[0] is None:
                blocked.append([i, pid])
                if i in uncertain:
                    unresolved.append([i, pid])
                    continue
            step = paths._crossing(p, q)
            if step is None:
                raise ArithmeticError('Admitted incidence crosses the axis')
            edges.append((i, pid, step))
    record = circuit.inventory(vertices, edges)
    if not unresolved and record['components'] != len(graph['components']):
        raise ArithmeticError('Incomplete DFN incidence graph')
    owners = []
    windings = []
    signs = {(i, j): k for i, j, k in edges} | {(j, i): -k for i, j, k in edges}
    for loop in record['loops']:
        (owner,) = {nodes[i]['component_id'] for i in loop if i >= 0}
        owners.append(owner)
        windings.append(sum(signs[i, j] for i, j in zip(loop, loop[1:])))
    return dict(
        inventory=record,
        owners=owners,
        windings=windings,
        blocked=blocked,
        unresolved=unresolved,
        axis_regions=sorted(uncertain),
        axis_components=sorted({nodes[i]['component_id'] for i in uncertain}),
    )


def _search_both(model, profile):
    sites = paths.Sites(model)
    results = []
    for backend in ('python', 'rust'):
        topo = catalog.run(circuit.NAME, profile['probe_angstroms'], backend=backend)
        data = getattr(topo, 'dfnd')
        receiving.route._check_model(data, model)
        started = process_time()
        row = search(sites, data.dfn.region_graph)
        result = row['inventory']
        print(
            backend,
            profile['probe_angstroms'],
            'rank',
            result['rank'],
            'owners',
            row['owners'],
            'axis regions, blocked, unresolved',
            len(row['axis_regions']),
            len(row['blocked']),
            len(row['unresolved']),
            'search s',
            round(process_time() - started, 3),
            flush=True,
        )
        results.append((topo, row))
    if results[0][1] != results[1][1]:
        raise ArithmeticError('Native winding searches differ')
    return results


@attributed('dfnd', route='benchlab')
def replay() -> dict:
    """Compare both native searches with each other and then with held evidence."""
    if sha256((circuit.CASE / 'dfn_protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed native experiment')
    receipt, models = circuit.inputs()
    pairs = list(zip(models, receipt['profiles'], strict=True))
    runs = [_search_both(model, p) for model, p in pairs]
    saved = geometry()
    if saved['models'] != [m.digest for m in models]:
        raise ValueError('Different geometric input')
    rows = []
    for (model, p), results, independent in zip(
        pairs, runs, saved['profiles'], strict=True
    ):
        (topo, record), (other, _) = results
        counts = catalog.inspect(topo, receipt, p)
        data = getattr(topo, 'dfnd')
        if (
            counts != catalog.inspect(other, receipt, p)
            or data.dfn.region_graph != getattr(other, 'dfnd').dfn.region_graph
        ):
            raise ArithmeticError('Different native or public results')
        mapping = {
            r['region_id']: locate(data, decode_point(r['representative_nm']))[
                'component_id'
            ]
            for r in p['regions']
        }
        if (
            len(set(mapping.values())) != counts['regions']
            or counts['regions'] != independent['components']
        ):
            raise ArithmeticError('Inconsistent component assignments')
        if (
            len(record['owners']) != len(independent['loops'])
            and not record['axis_components']
        ):
            raise ArithmeticError('Different winding components')
        row = dict(
            key=data.dfn.parameters['result_key'],
            mapping=mapping,
            counts=counts,
            search=record,
        )
        if p['loop']:
            owner = mapping[p['loop']['region_id']]
            trace = receiving.passage(
                model, data, _path(saved['selected']), enclosed_cycle=True
            )
            if trace['component'] != owner or set(record['owners']) != {owner}:
                raise ArithmeticError('Circuit ownership differs')
            (component,) = [
                c for c in data.dfn.region_graph['components'] if c['id'] == owner
            ]
            (feature,) = [
                f
                for f in topo.values()
                if getattr(f, 'component_key') == component['component_key']
            ]
            row.update(passage=trace, feature=feature.feature_id)
            print(
                'owner', owner, feature.feature_id, round(process_time(), 2), flush=True
            )
        elif record['owners']:
            raise ArithmeticError('Native winding contradicts the covered half-plane')
        rows.append(row)
    return dict(
        schema='topomt.benchlab.toroidal-dfn/1',
        protocol_sha256=PROTOCOL,
        geometry_sha256=GEOMETRY,
        profiles=rows,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, replay())
