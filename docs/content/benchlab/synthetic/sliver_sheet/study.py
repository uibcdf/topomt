"""Trace the sheet's strict DFND regions and openings into public Topography."""

from collections import Counter
from fractions import Fraction
from pathlib import Path

import topomt as tpm
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify.geometry import contains
from topomt import pyunitwizard as puw
from topomt.dfnd.data import DFNDData
from topomt.features import Channel, Mouth

from . import reference

RECEIVING_TOLERANCE_NM = Fraction('1e-14')


def run(
    probe_angstroms: float, pdb: Path = reference.PDB, *, backend: str = 'auto'
) -> tpm.Topography:
    """Execute a public strict query on the sheet with one worker."""
    return tpm.get_topography(
        str(pdb),
        method='dfnd',
        probe_radius=puw.quantity(probe_angstroms, 'angstroms'),
        connectivity_policy='shared_faces',
        min_size=0,
        backend=backend,
        workers=1,
    )


def _surface_side(face, witness, centers):
    """Identify a hull patch by its exact supporting triangle in sheet coordinates."""
    a, b, c = face
    u, v, w = (tuple(p[i] - a[i] for i in range(3)) for p in (b, c, witness))
    normal = (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )
    nz = normal[2]
    assert nz and sum(n * t for n, t in zip(normal, w, strict=True)) == 0
    alpha = (w[0] * v[1] - w[1] * v[0]) / nz
    beta = (u[0] * w[1] - u[1] * w[0]) / nz
    assert min(alpha, beta) >= 0 and alpha + beta <= 1, 'Patch is outside its face'
    signs = set()
    for p in centers:
        side = sum(normal[i] * (p[i] - a[i]) for i in range(3))
        if side:
            signs.add(side > 0)
    assert len(signs) == 1, 'Patch face is not a supporting plane of the atomic hull'
    return 'upper' if signs.pop() != (nz > 0) else 'lower'


def _verify_exclusion(topo, dfnd, graph, solid):
    assert not graph['nodes'] and not graph['patches'] and not topo.features
    dry = dfnd.dfn.components.dry
    assert Counter(i for bank in dry for i in bank.node_indices) == Counter(solid)
    for bank in dry:
        assert set(bank.tetrahedron_support) == {
            tuple(graph['cells'][i]['atom_indices']) for i in bank.node_indices
        }
    edges = {
        (row['source_tetrahedron_id'], row['target_tetrahedron_id'])
        for bank in dry
        for row in bank.raw_record['dry_edges']
    }
    assert edges == {
        (i, j) for i in solid for j in dfnd.mesh.neighbors(i) if j in solid and i < j
    }


def _verify_public_pairs(topo, graph, region_labels, opening_labels):
    channels = {f.component_key: f for f in topo.values() if isinstance(f, Channel)}
    mouths = {f.external_link_key: f for f in topo.values() if isinstance(f, Mouth)}
    assert len(channels) == len(graph['components'])
    assert len(mouths) == len(opening_labels)
    assert len(topo.features) == len(channels) + len(mouths)
    openings = {o['id']: o for o in graph['openings']}
    pairs = []
    for component in graph['components']:
        channel = channels[component['component_key']]
        assert channel.region_ids == component['region_ids']
        assert channel.classification['scope'] == 'topological_family'
        assert channel.n_mouths == 2
        label = region_labels[component['id']]
        sides = {}
        for opening_id in component['opening_ids']:
            opening = openings[opening_id]
            rect, side = opening_labels[opening_id]
            assert rect == label and opening['component_id'] == component['id']
            mouth = mouths[opening['external_link_key']]
            assert mouth.patch_ids == opening['patch_ids']
            assert topo.parents_of(mouth.feature_id) == {channel}
            sides[side] = mouth
        assert set(sides) == {'upper', 'lower'}
        assert topo.children_of(channel.feature_id) == set(sides.values())
        pairs.append(
            (
                label,
                channel.feature_id,
                sides['upper'].feature_id,
                sides['lower'].feature_id,
            )
        )
    return sorted(pairs)


def inspect(
    topo: tpm.Topography, probe_angstroms: float, *, reversed_rows: bool = False
) -> dict:
    """Check every returned representative against the independent sheet model."""
    expected = reference.read_centers_nm()
    if reversed_rows:
        expected = expected[::-1]
    dfnd: DFNDData = getattr(topo, 'dfnd')
    net = dfnd.network
    ids = list(map(int, net.atom_indices_map))
    assert ids == list(range(len(expected)))
    centers = tuple(point(row) for row in net.atom_coords.tolist())
    assert (
        max(
            abs(x - y)
            for p, q in zip(centers, expected, strict=True)
            for x, y in zip(p, q, strict=True)
        )
        <= RECEIVING_TOLERANCE_NM
    )
    (atom_radius,) = set(map(Fraction, net.atom_radii.tolist()))
    probe = Fraction(dfnd.dfn.query.probe_radius)
    assert abs(atom_radius - reference.ATOM_RADIUS_NM) <= RECEIVING_TOLERANCE_NM
    assert abs(probe - Fraction(str(probe_angstroms)) / 10) <= RECEIVING_TOLERANCE_NM
    model = reference.certify(centers, atom_radius, probe)

    graph = dfnd.dfn.region_graph
    assert graph is not None
    assert graph['domain'] == 'closed_atomic_center_hull'
    assert len(graph['components']) == len(model.regions)
    assert len(graph['openings']) == model.openings
    solid = {}
    for cell, indices in zip(graph['cells'], net.tetra_atoms, strict=True):
        assert cell['atom_indices'] == sorted(ids[i] for i in indices)
        a, b, c, d = (centers[i] for i in indices)
        try:
            tetrahedron = Tetrahedron((a, b, c, d))
        except ValueError:
            assert cell['rule'] == 'flat'
        else:
            assert cell['rule'] != 'flat'
            solid[cell['tetrahedron_id']] = tetrahedron
    result: dict = {
        'probe_radius': f'{probe_angstroms} angstroms',
        'channels': len(model.regions),
        'mouths': model.openings,
        'solid_tetrahedra': len(solid),
        'dry_tetrahedra': sum(len(c.node_indices) for c in dfnd.dfn.components.dry),
        'checked_region_witnesses': len(graph['nodes']),
        'checked_hull_patch_witnesses': 0,
        'public_mouth_pairs': [],
    }
    if not model.regions:
        _verify_exclusion(topo, dfnd, graph, solid.keys())
        return result

    radius2 = (atom_radius + probe) ** 2

    def locate(raw):
        witness = point([Fraction(v) for v in raw])
        assert all(
            sum((x - y) ** 2 for x, y in zip(witness, center, strict=True)) > radius2
            for center in centers
        ), 'DFND witness is not strictly free against all atoms'
        return witness, model.region_at(witness)

    node_labels = {}
    for node in graph['nodes']:
        witness, label = locate(node['witness_nm'])
        assert contains(solid[node['tetrahedron_id']], witness)
        node_labels[node['id']] = label
    assert Counter(i for c in graph['components'] for i in c['region_ids']) == Counter(
        node_labels.keys()
    )
    region_labels = {}
    for component in graph['components']:
        (label,) = {node_labels[i] for i in component['region_ids']}
        region_labels[component['id']] = label
    assert Counter(region_labels.values()) == Counter(model.regions)

    patch_labels = {}
    for patch in graph['patches']:
        if patch['on_hull']:
            witness, label = locate(patch['witness_nm'])
            face = [centers[i] for i in patch['atom_indices']]
            (owner,) = patch['region_ids']
            assert label == node_labels[owner]
            patch_labels[patch['id']] = label, _surface_side(face, witness, centers)
    assert Counter(i for o in graph['openings'] for i in o['patch_ids']) == Counter(
        patch_labels.keys()
    )
    opening_labels = {}
    for opening in graph['openings']:
        (label,) = {patch_labels[i] for i in opening['patch_ids']}
        assert label[0] == region_labels[opening['component_id']]
        opening_labels[opening['id']] = label
    assert Counter(opening_labels.values()) == Counter(
        (label, side) for label in model.regions for side in ('upper', 'lower')
    )
    result['checked_hull_patch_witnesses'] = len(patch_labels)
    result['public_mouth_pairs'] = _verify_public_pairs(
        topo, graph, region_labels, opening_labels
    )
    return result
