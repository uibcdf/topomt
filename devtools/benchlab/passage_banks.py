"""Compare two dry adjacency policies while keeping the wet geometry fixed."""

import argparse
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from typing import Literal

from devtools.benchlab import dry_banks as dry
from devtools.benchlab import opening_shape as prior
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.lateral_barrier import _passage
from devtools.benchlab.local_exit_reference import GROOVE, STUDIES, TUBE
from devtools.benchlab.local_moments import _load, _store
from devtools.benchlab.opening_shape import _save
from devtools.reference_validator.model import Tetrahedron
from devtools.reference_validator.verify._interval import _exact
from devtools.reference_validator.verify.geometry import volume
from topomt._ackredit import attributed
from topomt.dfnd.core.mesh_seams import boundary_faces
from topomt.dfnd.core.probe_regions import ProbeAtlas
from topomt.dfnd.data import DFNDData

FOLDER = STUDIES / GROOVE
PROTOCOL = sha256((FOLDER / 'passage_protocol.md').read_bytes()).hexdigest()
INPUTS = {
    (TUBE, 1.4): 'e6180cc4a2ee171615475d9100300c2299d04290e73a89ebb85209c77553428e',
    (GROOVE, 1.4): '067d6001138dfb04a79442ca95924976b798a77515b2212dad24203cffa2236b',
    (TUBE, 1.2): '721f214da6e8954612d3e70beb532d9c6882881a402d95d596b0489457a9351e',
    (GROOVE, 2.2): '8560b08730f553d7786bd571afe95b3e0fc3ba5e23b86e7bdef03895516efc5e',
}


def _partition(tets, size):
    """Reconstruct every adjacent pair from IDs of shared source atoms."""
    if size not in (2, 3):
        raise ValueError('Choose a face or edge')
    if len(set(tets)) != len(tets) or any(
        tuple(sorted(set(t))) != t or len(t) != 4 for t in tets
    ):
        raise ValueError('Expected distinct canonical tetrahedra')
    buckets = defaultdict(list)
    for i, tet in enumerate(tets):
        for key in combinations(tet, size):
            buckets[key].append(i)
    links = sorted(
        {pair for group in buckets.values() for pair in combinations(group, 2)}
    )
    return _connected(len(tets), links), links


def _connected(count, links):
    adj: list[set[int]] = [set() for _ in range(count)]
    for i, j in links:
        adj[i].add(j)
        adj[j].add(i)
    groups = []
    seen = set()
    for i in range(count):
        if i in seen:
            continue
        todo = [i]
        seen.add(i)
        component = []
        while todo:
            j = todo.pop()
            component.append(j)
            todo.extend(adj[j] - seen)
            seen.update(adj[j])
        groups.append(sorted(component))
    return groups


def _seams(coords, mesh, dry_tets):
    """Find contacts of positive area across different triangulations."""
    ids = sorted(coords)
    local = {k: i for i, k in enumerate(ids)}
    # Only the carrier planes enter this test. The dry set is already fixed.
    atlas = ProbeAtlas([coords[i] for i in ids], [0] * len(ids), 0)
    incident = defaultdict(list)
    owners = defaultdict(list)
    dry_index = {t: i for i, t in enumerate(dry_tets)}
    for tet in sorted(mesh):
        for face, h in atlas.planes(tuple(local[i] for i in tet)).items():
            incident[face].append(h)
            owners[face].append(tet)
    _, overlaps = boundary_faces(atlas, incident)
    result = []
    for a, b, polygon in overlaps:
        (left,), (right,) = owners[a], owners[b]
        if left in dry_index and right in dry_index:
            result.append(
                dict(
                    nodes=[dry_index[left], dry_index[right]],
                    faces=[[ids[i] for i in f] for f in (a, b)],
                    polygon_nm=[[str(F(x, atlas.scale)) for x in p] for p in polygon],
                )
            )
    return result


def _geometry(graph):
    # Changing the query changes the provenance keys even for the same patches.
    clean = graph.copy()
    for field, key in [
        ('components', 'component_key'),
        ('openings', 'external_link_key'),
    ]:
        clean[field] = [{k: v for k, v in r.items() if k != key} for r in graph[field]]
    return clean


def _adjacency(data, backend):
    query = data.dfn.query
    if query.dry_adjacency != 'face' or query.connectivity_policy != 'shared_faces':
        raise ValueError('Expected the strict face baseline')
    baseline, boundary = dry._supports(data)
    tets = sorted(t for group in baseline.values() for t in group)
    index = {t: i for i, t in enumerate(tets)}
    alternate = DFNDData(
        data.network,
        data.network.get_topography(
            query=replace(query, dry_adjacency='edge'), backend=backend, min_size=0
        ),
    )
    if _geometry(data.dfn.region_graph) != _geometry(alternate.dfn.region_graph):
        raise ValueError('Wet geometry changed with dry adjacency')
    groups = {}
    links = {}
    for policy, result, size in [('face', data, 3), ('edge', alternate, 2)]:
        expected, links[policy] = _partition(tets, size)
        native = {
            bank.component_id: sorted(index[tuple(t)] for t in bank.tetrahedron_support)
            for bank in result.dfn.components.dry
        }
        if sorted(native.values()) != expected:
            raise ValueError('Dry partition disagrees with source incidence')
        groups[policy] = native
    return tets, groups, links, boundary


def _survey(model, data, parent, backend):
    tets, groups, links, boundary = _adjacency(data, backend)
    coords = {a.source_id: a.center for a in model.atoms}
    mesh = [tuple(sorted(r['atom_indices'])) for r in data.dfn.region_graph['cells']]
    seams = _seams(coords, mesh, tets)
    area_groups = _connected(len(tets), [*links['face'], *(s['nodes'] for s in seams)])

    def cell(ids):
        return Tetrahedron(tuple(coords[i] for i in ids))

    cells = list(map(cell, tets))
    proofs = dry._cover(model, cells)
    dry._verify(model, cells, proofs)
    full = [
        cell(r['atom_indices'])
        for r in data.dfn.region_graph['cells']
        if r['rule'] != 'flat'
    ]
    hull = dry._moments(full)
    if hull[0] != volume(model.domain):
        raise ArithmeticError('Mesh volume differs from the reference hull')
    excluded = tuple(
        _exact(x) - y for x, y in zip(hull, _load(parent['moments']), strict=True)
    )
    dry_volume = sum((volume(c) for c in cells), F())
    if dry_volume > excluded[0].lower:
        raise ArithmeticError('Dry volume exceeds physical exclusion')
    records = {}
    for policy, banks in groups.items():
        records[policy] = {
            name: dict(
                nodes=members,
                **dry._dimensions([cells[i] for i in members], model.probe),
            )
            for name, members in banks.items()
        }
        if sum(F(row['volume_nm3']) for row in records[policy].values()) != dry_volume:
            raise ArithmeticError('Lost dry volume')
    return dict(
        tets=[list(t) for t in tets],
        seams=seams,
        area_groups=area_groups,
        boundary=boundary,
        coverage=proofs,
        face_links=[list(edge) for edge in links['face']],
        extra_links=[
            list(edge) for edge in sorted(set(links['edge']) - set(links['face']))
        ],
        banks=records,
        dry_nm3=str(dry_volume),
        dry_share=_save(_exact(dry_volume) / excluded[0]),
        obstacle=dict(
            moments=_store(excluded),
            **dry._scales(excluded, model.probe),
            closed_groups=dry._groups(model.atoms, model.probe, closed=True),
            strict_groups=dry._groups(model.atoms, model.probe, closed=False),
        ),
    )


def _receive(case, radius, backend):
    earlier = _read(prior.archive(case, radius), INPUTS[case, radius])
    model, topo, source = prior.receive(case, radius, backend)
    if earlier['source'] != source or earlier['protocol'] != prior.PROTOCOL:
        raise ValueError('Earlier public survey changed')
    (name,) = source['features']
    return model, getattr(topo, 'dfnd'), source, earlier['parents'][name]


@attributed('dfnd', route='benchlab')
def measure(
    case: str, radius: float, *, backend: Literal['python', 'rust'] = 'python'
) -> dict:
    """Compare strict dry partitions, obstruction and escape on one passage.

    Parameters
    ----------
    case, radius
        Registered case and probe radius in angstroms.
    backend
        Implementation for both strict graph queries.

    Returns
    -------
    dict
        Original identities, dry nodes and links, geometry in nm units,
        local barriers and paths with all tested chord blockers.

    Raises
    ------
    ValueError, ArithmeticError
        The query, graph or geometric evidence failed a required check.
    """
    if (case, radius) not in INPUTS:
        raise ValueError('Unknown passage or radius')
    model, data, source, parent = _receive(case, radius, backend)
    graph = _survey(model, data, parent, backend)
    atoms = {i for tet in graph['tets'] for i in tet}
    passage = _passage(model, case, atoms)
    return dict(
        protocol=PROTOCOL,
        input_sha256=INPUTS[case, radius],
        source=source,
        graph=graph,
        passage=passage,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case')
    parser.add_argument('radius', type=float)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, measure(args.case, args.radius))
