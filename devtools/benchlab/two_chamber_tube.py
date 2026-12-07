"""Reproduce the two-chamber tube from its versioned atomic-ball input."""

import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal

from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import segment_is_free

if TYPE_CHECKING:
    from topomt.dfnd.data import DFNDData

CASE = (
    Path(__file__).resolve().parents[2]
    / 'docs/content/benchlab/synthetic/two_chamber_tube'
)
INPUT_DIGEST = 'c71a5af39ef620bc412a5f1411cba414e9841d29ee64ec10dc85a903918034be'


def read_input() -> dict[str, Any]:
    """Read the byte-verified ball model, fixed positions and probe series."""
    source = (CASE / 'input_v1.json').read_bytes()
    if sha256(source).hexdigest() != INPUT_DIGEST:
        raise ValueError('The frozen two-chamber input has changed')
    return json.loads(source)


def reference_model(probe_nm: float) -> Model:
    """Construct the independent reference on the full atomic-center hull."""
    atoms = tuple(
        Atom(i, point((x, y, z)), Fraction(r))
        for i, x, y, z, r in read_input()['atoms']
    )
    centers = {a.center for a in atoms}
    axes = list(zip(*centers, strict=True))
    box = Box(point([min(axis) for axis in axes]), point([max(axis) for axis in axes]))
    # All centers lie inside by construction. The eight occupied corners
    # establish the other inclusion without asking DFND for its hull.
    if not set(box.vertices).issubset(centers):
        raise ValueError('This bounding box is not the atomic-center hull')
    return Model(
        atoms,
        Fraction(probe_nm),
        box,
        INPUT_DIGEST,
        interpretation='received_binary64_nm',
    )


def reference_profile(probe_nm: float) -> dict[str, Any]:
    """Check the complete topology, fixed anchors and three axial paths at one probe."""
    source = read_input()
    model = reference_model(probe_nm)
    checked = CheckedTopology(model, topology_certificate(model))
    points = {
        name: point(p)
        for name, p in (source['chamber_anchors'] | source['mouth_points']).items()
    }
    anchors = checked.query_anchors(anchors=points, pairs=[('left', 'right')])
    locations = anchors['locations']
    inventory = checked.result
    return dict(
        probe_radius_nm=probe_nm,
        model_sha256=model.digest,
        topology_certificate_sha256=anchors['topology_certificate_sha256'],
        n_regions=inventory['n_components'],
        n_openings=inventory['n_boundary_patches'],
        region_openings={
            r['region_id']: r['boundary_patch_ids'] for r in inventory['regions']
        },
        anchor_regions={
            name: locations[name]['region_id'] for name in source['chamber_anchors']
        },
        mouth_openings={
            name: locations[name]['boundary_patch_id']
            for name in source['mouth_points']
        },
        interior_path=anchors['pairs'][0]['connected'],
        axial_segments={
            name: segment_is_free(model, points[a], points[b])
            for name, a, b in (
                ('left_own_end', 'left', 'left_end'),
                ('between_chambers', 'left', 'right'),
                ('right_own_end', 'right', 'right_end'),
            )
        },
    )


def native_data(
    probe_nm: float, *, backend: Literal['auto', 'python', 'rust'] = 'auto'
) -> 'DFNDData':
    """Receive every explicit atomic radius and source ID on one strict DFN."""
    from topomt import pyunitwizard as puw
    from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
    from topomt.dfnd.data import DFNDData

    rows = read_input()['atoms']
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity([r[1:4] for r in rows], 'nm'),
        puw.quantity([r[4] for r in rows], 'nm'),
        atom_indices=[r[0] for r in rows],
    )
    query = DFNDQuery(probe_radius=probe_nm, connectivity_policy='shared_faces')
    return DFNDData(
        network, network.get_topography(query=query, backend=backend, min_size=0)
    )


def native_tree(
    *, backend: Literal['auto', 'python', 'rust'] = 'auto'
) -> dict[str, Any]:
    """Track the two chamber anchors and end centers through the four frozen probes."""
    from topomt import pyunitwizard as puw

    from .probe_radius_tree import probe_radius_tree

    source = read_input()
    radii = source['probe_radii_nm']
    return probe_radius_tree(
        native_data(radii[0], backend=backend),
        puw.quantity(radii, 'nm'),
        anchors={
            n: puw.quantity(p, 'nm') for n, p in source['chamber_anchors'].items()
        },
        mouth_points={
            n: puw.quantity(p, 'nm') for n, p in source['mouth_points'].items()
        },
        backend=backend,
    )
