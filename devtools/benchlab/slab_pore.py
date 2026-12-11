"""Check the frozen catalog slab's axial passage and its native representation."""

import argparse
import gzip
import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab.catalog_topology import ROOT, STUDIES
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.offset_window_evaluation import _open_component_receiving
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.reference_validator.model import Atom, Box, HullDomain, Model, point
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.data import DFNDData

CASE = STUDIES / 'slab_pore_r4_t6'
PDB = ROOT / 'topomt/data/synthetic/slab_pore_r4_t6.pdb'
PDB_SHA = '90b8775562d95d3df7fd0995f2fcbc6d2fc58c34e079b54196b682be21e7e54d'
PROTOCOL = '9a9847cf9879698780b98322313656853033d6ad80ca2e5f92821a114852b0e8'
RADIUS_NM = 0.188
PROBE_NM = 0.14


def model() -> Model:
    """Receive the original argon coordinates using their binary64 nm values."""
    raw = PDB.read_bytes()
    if (
        sha256(raw).hexdigest() != PDB_SHA
        or sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL
    ):
        raise ValueError('The slab input or protocol differs from its frozen version')
    rows = [s for s in raw.splitlines() if s.startswith((b'ATOM  ', b'HETATM'))]
    atoms = tuple(
        Atom(
            i,
            point([float(s[k : k + 8]) / 10 for k in (30, 38, 46)]),
            Fraction(RADIUS_NM),
        )
        for i, s in enumerate(rows)
    )
    axes = tuple(zip(*(a.center for a in atoms)))
    enclosure = Box(point(tuple(map(min, axes))), point(tuple(map(max, axes))))
    return Model(
        atoms,
        Fraction(PROBE_NM),
        enclosure,
        PDB_SHA,
        interpretation='received_binary64_nm',
    ).with_center_hull()


def _axis(domain: HullDomain) -> dict:
    low = max(Fraction(d, c) for _, _, c, d in domain.planes if c < 0)
    high = min(Fraction(d, c) for _, _, c, d in domain.planes if c > 0)
    if low >= high or any(c == 0 and d < 0 for _, _, c, d in domain.planes):
        raise ValueError('The vertical axis must meet the checked hull')
    return dict(
        low=point((0, 0, low)),
        mid=point((0, 0, (low + high) / 2)),
        high=point((0, 0, high)),
    )


def reference() -> dict:
    """Check both exterior points, the entire path and the physical incidence."""
    source = model()
    hull = source.domain
    assert isinstance(hull, HullDomain)
    axis = _axis(hull)
    physical = _measure(source, axis)
    locations = physical['locations']
    target = locations['mid']['region']
    endpoints = [locations[n]['opening'] for n in ('low', 'high')]
    free_axis = segment_is_free(source, axis['low'], axis['high'])
    return dict(
        schema='topomt.benchlab.slab-pore.reference/1',
        input_sha256=PDB_SHA,
        protocol_sha256=PROTOCOL,
        probe_nm=PROBE_NM,
        atom_radius_nm=RADIUS_NM,
        atom_count=len(source.atoms),
        axis_nm={name: list(map(str, v)) for name, v in axis.items()},
        free_axis=free_axis,
        has_two_distinct_ends=(
            free_axis
            and None not in endpoints
            and len(set(endpoints)) == 2
            and all(v['free'] and v['region'] == target for v in locations.values())
        ),
        physical=physical,
    )


def _native(
    source: Model, axis: dict, backend: Literal['python', 'rust']
) -> tuple[DFNDData, dict]:
    network, raw = native_result(source, backend=backend)
    topo = _topography_from_dfnd_result(None, network, raw)
    data: DFNDData = getattr(topo, 'dfnd')
    _check_model(data, source)
    graph = data.dfn.region_graph
    assert graph is not None
    anchors = {
        name: locate_anchor(
            data, puw.quantity(list(map(Fraction, coords)), 'nm'), backend=backend
        )
        for name, coords in axis.items()
    }
    midpoint_component = anchors['mid']['component_id']
    pore = next(
        (
            f
            for f in topo.values()
            if getattr(f, 'component_id', None) == f'WET-{midpoint_component}'
            and f.feature_type != 'mouth'
        ),
        None,
    )
    return data, dict(
        result_key=data.dfn.parameters['result_key'],
        graph=graph,
        anchors=anchors,
        public_features=dict(Counter(f.feature_type for f in topo.values())),
        midpoint_public_type=pore.feature_type if pore else None,
        midpoint_public_children=len(topo.children_of(pore.feature_id))
        if pore
        else None,
    )


def observe(reference_file: Path) -> dict:
    """Compare Python and Rust and map the public channel to the checked hull."""
    raw = reference_file.read_bytes()
    reference = json.loads(gzip.decompress(raw))
    source = model()
    if (
        reference['input_sha256'] != PDB_SHA
        or reference['physical']['model_sha256'] != source.digest
    ):
        raise ValueError('The native observation must receive the exact checked slab')
    data, python = _native(source, reference['axis_nm'], 'python')
    rust_data, rust = _native(source, reference['axis_nm'], 'rust')
    out = dict(
        schema='topomt.benchlab.slab-pore.observation/1',
        reference_sha256=sha256(raw).hexdigest(),
        scientific_attribution=dict(
            python=data.attribution, rust=rust_data.attribution
        ),
    )
    if python != rust:
        return dict(out, status='backend_disagreement', python=python, rust=rust)
    checked = _open_component_receiving(
        source, bounding_box(source), data, reference['physical']
    )
    mid = python['anchors']['mid']['component_id']
    physical_mid = reference['physical']['locations']['mid']['region']
    matches = [
        m['reference_region'] for m in checked['matches'] if m['component_id'] == mid
    ]
    return dict(
        out,
        status='measured',
        physical_matches=checked,
        midpoint_agrees=matches == [physical_mid],
        native=python,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--observe-reference', type=Path)
    args = parser.parse_args()
    _write(
        args.output,
        observe(args.observe_reference) if args.observe_reference else reference(),
    )
