"""Check the passage from the strict DFN to public Pocket, Mouth and Void."""

from fractions import Fraction
from typing import Literal

import topomt as tpm
from devtools.reference_validator.model import Atom, Tetrahedron, point
from devtools.reference_validator.verify.geometry import contains, point_is_free
from devtools.reference_validator.verify.polytope import _evaluate
from topomt import pyunitwizard as puw
from topomt.dfnd.data import DFNDData
from topomt.features import Mouth, Pocket, Void

from . import reference


def run(
    variant: str, *, backend: Literal['auto', 'python', 'rust'] = 'auto'
) -> tpm.Topography:
    """Run one frozen wall profile through the public DFND entry point."""
    return tpm.get_topography(
        str(reference.PDBS[variant]),
        method='dfnd',
        probe_radius=puw.quantity(reference.PROBE_ANGSTROMS, 'angstroms'),
        connectivity_policy='shared_faces',
        min_size=0,
        backend=backend,
        workers=1,
    )


def inspect(topo: tpm.Topography, certified: reference.WallReference) -> dict:
    """Match native region and mouth witnesses to the exact reference."""
    dfnd: DFNDData = getattr(topo, 'dfnd')
    net = dfnd.network
    model = certified.model
    atoms = tuple(
        Atom(int(i), point(x), Fraction(float(r)))
        for i, x, r in zip(
            net.atom_indices_map, net.atom_coords.tolist(), net.atom_radii, strict=True
        )
    )
    assert atoms == model.atoms, 'Native centers, radii or atom identities differ'
    assert Fraction(dfnd.dfn.query.probe_radius) == model.probe
    graph = dfnd.dfn.region_graph
    assert graph is not None and graph['domain'] == 'closed_atomic_center_hull'
    assert len(graph['components']) == certified.regions
    assert len(graph['openings']) == certified.openings
    (region,) = graph['components']
    assert region['region_ids'] == [n['id'] for n in graph['nodes']]

    def free_witness(record):
        q = point([Fraction(v) for v in record['witness_nm']])
        assert point_is_free(model, q), 'Witness collides with a source atom'
        assert all(_evaluate(plane, q) <= 0 for plane in certified.faces.values())
        return q

    for node in graph['nodes']:
        q = free_witness(node)
        a, b, c, d = graph['cells'][node['tetrahedron_id']]['atom_indices']
        assert contains(Tetrahedron(tuple(atoms[i].center for i in (a, b, c, d))), q)

    parents = [f for f in topo.values() if f.feature_type != 'mouth']
    (feature,) = parents
    assert type(feature) is (Pocket if certified.openings else Void)
    assert getattr(feature, 'region_ids') == region['region_ids']
    assert getattr(feature, 'component_key') == region['component_key']
    assert getattr(feature, 'classification')['scope'] == 'topological_family'
    assert getattr(feature, 'n_mouths') == certified.openings
    assert len(topo.features) == 1 + certified.openings
    children = topo.children_of(feature.feature_id)
    hull = [p for p in graph['patches'] if p['on_hull']]
    faces = []
    for patch in hull:
        q = free_witness(patch)
        face = tuple(patch['atom_indices'])
        assert face in certified.opening_faces
        assert _evaluate(certified.faces[face], q) == 0
        (owner,) = patch['region_ids']
        assert owner in region['region_ids']
        faces.append(face)
    assert set(faces) == certified.opening_faces

    if certified.openings:
        (opening,), (mouth,) = graph['openings'], children
        assert isinstance(mouth, Mouth)
        assert opening['component_id'] == region['id']
        assert region['opening_ids'] == [opening['id']]
        assert mouth.patch_ids == opening['patch_ids'] == [p['id'] for p in hull]
        assert getattr(mouth, 'external_link_key') == opening['external_link_key']
        assert topo.parents_of(mouth.feature_id) == {feature}
    else:
        assert not children and not region['opening_ids']

    return {
        'feature': type(feature).__name__,
        'regions': len(graph['components']),
        'mouths': len(children),
        'mouth_faces': sorted(tuple(i + 1 for i in face) for face in faces),
        'region_witnesses': len(graph['nodes']),
        'hull_witnesses': len(hull),
    }
