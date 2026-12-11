"""Follow wet region descendants and distinguish lost and multi-sided parents."""

import argparse
import gzip
import json
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import topomt as tpm
from devtools.benchlab import moving_throat as tube
from devtools.benchlab.branch_attachment import _partition_matches
from devtools.benchlab.catalog_topology import _received_model
from devtools.benchlab.chamber_lineage import parent_pairs
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _check_model, native_data
from devtools.reference_validator.model import Tetrahedron, point
from docs.content.benchlab.synthetic.separated_gates import study as gates
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd.data import DFNDData
from topomt.dfnd.mouth_profile import _crossing_kernel

CASE = Path(gates.__file__).parent
PROTOCOL = 'bf3584bf8d66ebe5ab0da3cd820b094357956ebf7b774d92989afe579ee28056'
PDB = '643643ccbb4820cbc4e7f19e4b226bba1bad420ffeef06893d37188fd0fe8132'
LATE = '295af25566a7f0a09c9bd2dab65d0891f085dd42e8e0490aaca8eb9a8433aaf1'


def disposition(owners: list[int]) -> str:
    """Classify the distinct larger-probe finite owners of a wet region."""
    if not owners:
        return 'extinct'
    return 'unique' if len(set(owners)) == 1 else 'transition'


def _edges(graph):
    for component in graph['components']:
        edges, _ = _crossing_kernel(graph, component)
        for i, neighbors in edges.items():
            for j, count in neighbors.items():
                if i < j:
                    yield [i, j, count]


def _links(graph, nodes):
    links: dict[str, list] = dict(within=[], direct=[], transition=[], extinction=[])
    for i, j, count in _edges(graph):
        a, b = nodes[i], nodes[j]
        status = {a['status'], b['status']}
        if 'extinct' in status:
            key = 'extinction'
        elif 'transition' in status:
            key = 'transition'
        else:
            key = 'direct' if a['owners'] != b['owners'] else 'within'
        links[key].append([i, j, count])
    return links


def transfer_regions(smaller: DFNDData, larger: DFNDData, names: dict) -> dict:
    """Assign each parent from all its children on one strict fixed mesh.

    Names key the sorted source atoms for display only. Assignment uses
    exact witness location within the parent tetrahedron. A missing or
    nonunique inclusion stops the entire transfer before classifying losses.
    """
    pairs = parent_pairs(smaller, larger, backend='python')
    small, large = smaller.dfn.region_graph, larger.dfn.region_graph
    if small is None or large is None:
        raise ValueError('Strict region graphs required')
    cells = {c['tetrahedron_id']: tuple(c['atom_indices']) for c in small['cells']}
    children = defaultdict(list)
    for child, parent in pairs:
        children[parent].append(child)
    nodes = {}
    for node in small['nodes']:
        i = node['id']
        ids = children[i]
        owners = sorted({large['nodes'][j]['component_id'] for j in ids})
        nodes[i] = dict(
            id=i,
            carrier=names[cells[node['tetrahedron_id']]],
            children=ids,
            owners=owners,
            status=disposition(owners),
        )
    return dict(
        keys=[d.dfn.parameters['result_key'] for d in (smaller, larger)],
        pairs=pairs,
        nodes=list(nodes.values()),
        links=_links(small, nodes),
        later_links=list(_edges(large)),
    )


def _witness(node):
    return point(list(map(Fraction, node['witness_nm'])))


def _references(cuts, level, names, model):
    """Check every current and later witness in each smaller-probe tetrahedron."""
    data = cuts[level]
    model = replace(model, probe=Fraction(data.dfn.query.probe_radius))
    _check_model(data, model)
    centers = {a.source_id: a.center for a in model.atoms}
    graph = data.dfn.region_graph
    witnesses = {str(n['id']): _witness(n) for n in graph['nodes']}
    hull, _ = _measure_with_context(model, witnesses)
    labels = [hull['locations'][str(n['id'])]['region'] for n in graph['nodes']]
    owners = [n['component_id'] for n in graph['nodes']]
    if not all(v['free'] for v in hull['locations'].values()) or not _partition_matches(
        owners, labels, set(hull['incidence'])
    ):
        raise ArithmeticError('Whole-hull ownership differs')
    proofs = {}
    flat = []
    for cell in graph['cells']:
        atoms = tuple(cell['atom_indices'])
        if cell['rule'] == 'flat':
            # A mesh row of zero volume cannot be queried as a tetrahedron.
            if cell['region_ids']:
                raise ArithmeticError('Wet region assigned to a flat row')
            flat.append(atoms)
            continue
        domain = Tetrahedron(tuple(centers[i] for i in atoms))
        queries = {
            f'{j}/{n["id"]}': _witness(n)
            for j in range(level, len(cuts))
            for n in cuts[j].dfn.region_graph['nodes']
            if n['tetrahedron_id'] == cell['tetrahedron_id']
        }
        proof, _ = _measure_with_context(replace(model, domain=domain), queries)
        local = [
            proof['locations'][f'{level}/{i}']['region'] for i in cell['region_ids']
        ]
        if (
            not all(v['free'] for v in proof['locations'].values())
            or len(local) != len(set(local))
            or set(local) != set(proof['incidence'])
        ):
            raise ArithmeticError('Incomplete tetrahedron partition')
        proofs[names[atoms]] = proof
    return dict(
        level=level, probe_nm=float(model.probe), hull=hull, local=proofs, flat=flat
    )


def check_pairs(row: dict, reference: dict, later: int) -> None:
    """Require each later witness and its proposed parent to share a local owner."""
    level = reference['level']
    carriers = {n['id']: n['carrier'] for n in row['nodes']}
    for child, parent in row['pairs']:
        loc = reference['local'][carriers[parent]]['locations']
        if loc[f'{level}/{parent}']['region'] != loc[f'{later}/{child}']['region']:
            raise ArithmeticError('Incorrect local parent')


def _gates():
    base = tpm.get_topography(
        str(gates.PDB),
        method='dfnd',
        connectivity_policy='shared_faces',
        probe_radius=puw.quantity(1.0, 'angstroms'),
        min_size=0,
        backend='python',
        workers=1,
    ).dfnd
    cuts = [base] + [
        base.at_probe(
            puw.quantity(r, 'angstroms'), backend='python', workers=1, min_size=0
        )
        for r in (1.38, 1.4)
    ]
    names = {tuple(i - 1 for i in ids): k for k, ids in gates.CELLS.items()}
    first, last, direct = (
        transfer_regions(cuts[a], cuts[b], names) for a, b in ((0, 1), (1, 2), (0, 2))
    )
    parents = dict(first['pairs'])
    if {i: parents[j] for i, j in last['pairs']} != dict(direct['pairs']):
        raise ArithmeticError('Direct and composed parents differ')
    model = _received_model(base, PDB).with_center_hull()
    checks = [_references(cuts, i, names, model) for i in range(len(cuts))]
    check_pairs(first, checks[0], 1)
    check_pairs(last, checks[1], 2)
    check_pairs(direct, checks[0], 2)
    return dict(first=first, last=last, direct=direct, checks=checks)


def _late():
    raw = (tube.CASE / 'moving_throat_results_v1.json.gz').read_bytes()
    if sha256(raw).hexdigest() != LATE:
        raise ValueError('The frozen loss control changed')
    saved = json.loads(gzip.decompress(raw))['late']
    names = {tuple(ids): str(i) for i, ids in enumerate(saved['graph']['carriers'])}
    model = tube.model_for('late')
    base = native_data(model, backend='python')
    large = base.at_probe(puw.quantity(0.220, 'nm'), backend='python', workers=1)
    row = transfer_regions(base, large, names)
    row['checks'] = [_references([base, large], i, names, model) for i in (0, 1)]
    check_pairs(row, row['checks'][0], 1)
    nodes = row['nodes']
    numbers = {n['id']: int(n['carrier']) for n in nodes}
    halves = defaultdict(list)
    for n in nodes:
        halves[tuple(n['owners'])].append(numbers[n['id']])
    original = saved['estimate']['two_probes']
    if (
        sorted(halves.pop((), [])) != original['tie']
        or sorted(sorted(s) for s in halves.values())
        != sorted([original['a'], original['b']])
        or sorted(
            [*sorted((numbers[i], numbers[j])), w] for i, j, w in row['links']['direct']
        )
        != saved['lost']
    ):
        raise ArithmeticError('The two-probe transfer differs from the original cut')
    return row


@attributed('dfnd', route='benchlab')
def run() -> dict:
    """Replay two distinct reasons why an open wet region lacks a unique side."""
    if (
        sha256((CASE / 'region_transfer_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
        or sha256(gates.PDB.read_bytes()).hexdigest() != PDB
    ):
        raise ValueError('Changed protocol or six-carbon input')
    return dict(
        schema='topomt.benchlab.region-transfer/1',
        protocol_sha256=PROTOCOL,
        pdb_sha256=PDB,
        loss_control_sha256=LATE,
        gates=_gates(),
        late=_late(),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, run())
