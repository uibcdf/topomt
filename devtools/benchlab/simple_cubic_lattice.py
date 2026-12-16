"""Compare the finite cubic lattice to exact regions, openings and through-lines."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from typing import Literal

from devtools.benchlab.boundary_passage import boundary_passage
from devtools.benchlab.catalog_topology import STUDIES, _check_public
from devtools.benchlab.check_shared_faces import check_witness_partitions
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt._ackredit import attributed
from topomt.dfnd.api import _topography_from_dfnd_result

CASE = STUDIES / 'simple_cubic_lattice'
INPUT = 'ccff876837e7a36d4e1795426e55863adb7d65642904bf4a74dee32764ac85f7'
D = Fraction(1, 2)


def model_at(step: int) -> Model:
    """Read one frozen probe, in steps of 1/16 nm, on the same 27 sites."""
    raw = (CASE / 'input_v1.json').read_bytes()
    if (
        sha256(raw).hexdigest() != INPUT
        or type(step) is not int
        or step not in range(1, 6)
    ):
        raise ValueError('Unexpected lattice input or probe')
    data = json.loads(raw)
    return Model.from_spheres(
        data['centers'],
        [data['atom_radius']] * 27,
        data['probe_radii'][step - 1],
        domain=Box(point([-D] * 3), point([D] * 3)),
    ).with_center_hull()


def _through_lines(model, axis):
    clear = 0
    for pair in product((-D / 2, D / 2), repeat=2):
        a, b = list(pair), list(pair)
        a.insert(axis, -D)
        b.insert(axis, D)
        clear += segment_is_free(model, point(a), point(b))
    return clear


def _side(graph, model, axis, position):
    # Select a whole square face independently of the open patch witnesses.
    sites = {a.source_id for a in model.atoms if a.center[axis] == position}
    return [
        p['id']
        for p in graph['patches']
        if p['on_hull'] and sites.issuperset(p['atom_indices'])
    ]


@attributed('dfnd', route='benchlab')
def observe(step: int, *, backend: Literal['python', 'rust'] = 'python') -> dict:
    """Compare the checked hull partition with strict DFND and its public owners."""
    model = model_at(step)
    checked = CheckedTopology(model, topology_certificate(model))
    lines = [_through_lines(model, axis) for axis in range(3)]
    network, raw = native_result(model, backend=backend)
    topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    graph = data.dfn.region_graph
    reference = check_witness_partitions(graph, checked)
    counts = _check_public(topo, graph)
    parents = []
    for feature in topo.values():
        if feature.feature_type == 'mouth':
            continue
        profile = topo.get_feature_depth_profile(feature.feature_id)
        component = data.dfn.components[feature.component_id]
        parents.append(
            dict(
                id=feature.feature_id,
                family=feature.feature_type,
                component_id=profile['component_id'],
                component_key=profile['component_key'],
                wall_faces=component.n_wall_faces,
                opening_ids=sorted(profile['openings']),
                mouths=sorted(
                    c.feature_id for c in topo.children_of(feature.feature_id)
                ),
            )
        )
    axes = {}
    for i, axis in enumerate('xyz'):
        ends = [_side(graph, model, i, x) for x in (-D, D)]
        passage = boundary_passage(data, *ends)
        if lines[i] != (4 if passage['component_ids'] else 0):
            raise ValueError('Lattice crossing differs from the all-atom prediction')
        # The enclosing study records the combined scientific attribution.
        axes[axis] = dict(
            clear_lines=lines[i],
            sides=passage['sides'],
            status=passage['status'],
            component_ids=passage['component_ids'],
            result_key=passage['result_key'],
        )
    dry = sorted(t for bank in data.dfn.components.dry for t in bank.node_indices)
    if dry != sorted(
        c['tetrahedron_id']
        for c in graph['cells']
        if c['rule'] != 'flat' and not c['region_ids']
    ):
        raise ValueError('Incomplete fully dry cell partition')
    return dict(
        model=model.digest,
        probe_nm=float(model.probe),
        backend=backend,
        result_key=data.dfn.parameters['result_key'],
        reference=reference,
        axes=axes,
        parents=parents,
        public=dict(counts),
        dry_cell_ids=dry,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    path = parser.parse_args().output
    if path.exists():
        parser.error('Choose a fresh output path')
    _write(path, dict(input_sha256=INPUT, profiles=[observe(i) for i in range(1, 6)]))
