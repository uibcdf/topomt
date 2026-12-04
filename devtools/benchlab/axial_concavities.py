"""Replay the frozen deep-well and long-pore BenchLab profiles."""

import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from typing import Literal

import topomt as tpm
from devtools.reference_validator.model import (
    Atom,
    Box,
    Model,
    Tetrahedron,
    decode_point,
    point,
)
from devtools.reference_validator.verify.geometry import (
    contains,
    point_is_free,
    segment_is_free,
)
from devtools.reference_validator.verify.polytope import _evaluate
from topomt import pyunitwizard as puw
from topomt.dfnd.data import DFNDData
from topomt.features import Channel, Mouth, Pocket

ROOT = Path(__file__).resolve().parents[2]
STUDIES = ROOT / 'docs/content/benchlab/synthetic'
CASES = ('deep_narrow_well', 'long_pore')
PDBS = {
    case: ROOT / 'topomt/data/synthetic' / f'pathological_{case}.pdb' for case in CASES
}
PROBE_ANGSTROMS = 1.4


def read_reference(case: str) -> dict:
    """Open the versioned reference summary and verify its frozen PDB."""
    pdb = PDBS[case]
    reference = json.loads((STUDIES / case / 'reference_v1.json').read_text())
    if (
        reference['schema'] != 'topomt.benchlab.axial-concavity-reference/1'
        or reference['case'] != case
        or reference['pdb_sha256'] != sha256(pdb.read_bytes()).hexdigest()
    ):
        raise ValueError('The reference summary and frozen catalog PDB differ')
    return reference


def run(
    case: str, *, backend: Literal['auto', 'python', 'rust'] = 'auto'
) -> tpm.Topography:
    """Analyze the original PDB with one worker and the strict query."""
    return tpm.get_topography(
        str(PDBS[case]),
        method='dfnd',
        probe_radius=puw.quantity(PROBE_ANGSTROMS, 'angstroms'),
        connectivity_policy='shared_faces',
        min_size=0,
        backend=backend,
        workers=1,
    )


def _witness(
    model: Model, carrier: Tetrahedron, record: dict
) -> tuple[Fraction, Fraction, Fraction]:
    x = point([Fraction(value) for value in record['witness_nm']])
    assert contains(carrier, x), 'Witness is outside its source tetrahedron'
    assert point_is_free(model, x), 'Witness collides with an expanded atomic ball'
    return x


def inspect(topo: tpm.Topography, reference: dict) -> dict:
    """Check the received model, local witnesses and public mouth ownership."""
    dfnd: DFNDData = getattr(topo, 'dfnd')
    network = dfnd.network
    atoms = tuple(
        Atom(int(i), point(x), Fraction(float(r)))
        for i, x, r in zip(
            network.atom_indices_map,
            network.atom_coords.tolist(),
            network.atom_radii,
            strict=True,
        )
    )
    axes = tuple(zip(*(a.center for a in atoms)))
    box = Box(point(tuple(map(min, axes))), point(tuple(map(max, axes))))
    model = Model(
        atoms,
        Fraction(dfnd.dfn.query.probe_radius),
        box,
        reference['pdb_sha256'],
        interpretation='received_binary64_nm',
    )
    assert model.digest == reference['input_box_model_sha256'], (
        'Received steric inputs differ'
    )
    anchors = {key: decode_point(x) for key, x in reference['axis_points_nm'].items()}
    for key, state in reference['axis_point_states'].items():
        assert point_is_free(model, anchors[key]) == (state == 'free')
    start, end = reference['cleared_axis_segment']
    assert segment_is_free(model, anchors[start], anchors[end])

    graph = dfnd.dfn.region_graph
    assert graph is not None and graph['domain'] == 'closed_atomic_center_hull'
    assert len(graph['components']) == reference['reference_regions'] == 1
    (region,) = graph['components']
    assert sorted(region['region_ids']) == sorted(node['id'] for node in graph['nodes'])
    centers = {atom.source_id: atom.center for atom in atoms}
    carriers = {}
    for node in graph['nodes']:
        cell = graph['cells'][node['tetrahedron_id']]
        carrier = Tetrahedron(tuple(centers[i] for i in cell['atom_indices']))
        _witness(model, carrier, node)
        carriers[node['id']] = carrier

    (feature,) = [item for item in topo.values() if not isinstance(item, Mouth)]
    expected_family = {'Channel': Channel, 'Pocket': Pocket}[reference['public_family']]
    assert type(feature) is expected_family
    assert getattr(feature, 'region_ids') == region['region_ids']
    assert getattr(feature, 'component_key') == region['component_key']
    assert getattr(feature, 'classification')['scope'] == 'topological_family'
    faces = {
        tuple(face['source_ids']): (end, tuple(int(v) for v in face['coefficients']))
        for end, records in reference['boundary_faces'].items()
        for face in records
    }
    mouths = topo.children_of(feature.feature_id)
    openings = {row['external_link_key']: row for row in graph['openings']}
    assert len(topo.features) == 1 + len(mouths)
    assert (
        len(mouths)
        == len(openings)
        == len(reference['boundary_faces'])
        == getattr(feature, 'n_mouths')
    )
    assert set(region['opening_ids']) == {entry['id'] for entry in openings.values()}
    hull_patches = {patch['id'] for patch in graph['patches'] if patch['on_hull']}
    mouth_faces = {}
    seen_patches = set()
    seen_faces = set()
    for mouth in mouths:
        assert isinstance(mouth, Mouth)
        assert topo.parents_of(mouth.feature_id) == {feature}
        opening = openings[getattr(mouth, 'external_link_key')]
        assert opening['component_id'] == region['id']
        assert mouth.patch_ids == opening['patch_ids']
        ends = set()
        support = []
        for index in mouth.patch_ids:
            assert index in hull_patches and index not in seen_patches
            patch = graph['patches'][index]
            (owner,) = patch['region_ids']
            assert owner in region['region_ids']
            face = tuple(patch['atom_indices'])
            side, plane = faces[face]
            x = _witness(model, carriers[owner], patch)
            assert _evaluate(plane, x) == 0
            ends.add(side)
            seen_patches.add(index)
            seen_faces.add(face)
            support.append(tuple(i + 1 for i in face))
        (side,) = ends
        assert side not in mouth_faces
        mouth_faces[side] = sorted(support)
    assert seen_patches == hull_patches
    assert seen_faces == set(faces)
    return {
        'feature': type(feature).__name__,
        'regions': len(graph['components']),
        'region_witnesses': len(graph['nodes']),
        'hull_face_witnesses': len(hull_patches),
        'mouth_faces': dict(sorted(mouth_faces.items())),
    }
