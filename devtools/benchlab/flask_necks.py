"""Compare two frozen catalogue flasks using the same 1.4 Å probe."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from devtools.benchlab.catalog_reference import uniform_pdb_model
from devtools.benchlab.catalog_topology import ROOT, STUDIES
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.slab_pore import _native
from devtools.benchlab.tetrahedron_connectivity import _boundary_count
from devtools.reference_validator.model import HullDomain, Model, point
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from devtools.reference_validator.verify.polytope import _evaluate

PROTOCOL = '1d09f114ed0c9bccfbad2b6af52cccb3772a8875f9c9ba65cd92866640f3f8c7'
FOCUSED_PROTOCOL = '27de5a8d2354104e9162df24befcba5e75fc38518e8d7c4fd1a4fcbc189e609f'
PDBS = {
    'narrow': '3e20f16434cbe02e73a5ea51fc0526b416f75a974a003fb1c774b5610f094b4d',
    'wide': 'ed8a46c1e1da625aefa8bb4d77ea91ff307714911e64871112e1421fb59c8180',
}
PROBE = 0.14
RADIUS = 0.188


def fixture(case: str) -> Model:
    """Receive the checked centre hull of the exact archived argon input."""
    if (
        sha256((STUDIES / 'flask_neck_narrow' / 'protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The paired flask protocol has changed')
    pdb = ROOT / 'topomt/data/synthetic' / f'flask_neck_{case}.pdb'
    return uniform_pdb_model(
        pdb, PDBS[case], Fraction(RADIUS), Fraction(PROBE)
    ).with_center_hull()


def _anchors(domain: HullDomain) -> dict:
    top = min(Fraction(d, y) for _, y, _, d in domain.planes if y > 0)
    neck = Fraction(6, 5)
    if top <= neck or any(d < 0 for _, _, _, d in domain.planes):
        raise ValueError('The registered origin and neck must be within the flask hull')
    return dict(mid=point((0, 0, 0)), neck=point((0, neck, 0)), tip=point((0, top, 0)))


def reference(case: str, *, proof: dict | None = None) -> dict:
    """Enumerate all physical components and check the route along the neck axis."""
    source = fixture(case)
    hull = source.domain
    assert isinstance(hull, HullDomain)
    anchors = _anchors(hull)
    physical = _measure(source, anchors, proof=proof)
    center = physical['locations']['mid']
    axial = {
        a + '_' + b: segment_is_free(source, anchors[a], anchors[b])
        for a, b in [('mid', 'neck'), ('neck', 'tip'), ('mid', 'tip')]
    }
    return dict(
        schema='topomt.benchlab.flask-necks.reference/1',
        case=case,
        protocol_sha256=PROTOCOL,
        pdb_sha256=PDBS[case],
        probe_nm=PROBE,
        atom_radius_nm=RADIUS,
        atom_count=len(source.atoms),
        axis_nm={k: list(map(str, v)) for k, v in anchors.items()},
        free_axis=axial,
        chamber_reachable_openings=(
            physical['incidence'][center['region']] if center['free'] else None
        ),
        physical=physical,
    )


def _surface_coverage(source: Model) -> dict:
    # The input subset defines the surface; all potentially intersecting balls
    # from the original source still participate in the coverage proof.
    subset = tuple(a for a in source.atoms if a.center[1] <= Fraction(17, 20))
    cage = replace(source, atoms=subset, domain=bounding_box(source)).with_center_hull()
    domain = cage.domain
    assert isinstance(domain, HullDomain)
    by_center = {a.center: a.source_id for a in subset}
    unchecked = []
    n_triangles = 0
    for plane in domain.planes:
        facet = [v for v in domain.vertices if _evaluate(plane, v) == 0]
        # Every triangle remains in the convex facet. By Carathéodory in a
        # plane, the union of these vertex triples covers the entire facet.
        for triangle in combinations(facet, 3):
            axes = tuple(zip(*triangle))
            bounds = [(min(k), max(k)) for k in axes]
            atoms = tuple(
                a
                for a in source.atoms
                if sum(
                    max(lo - x, Fraction(), x - hi) ** 2
                    for x, (lo, hi) in zip(a.center, bounds, strict=True)
                )
                <= (a.radius + source.probe) ** 2
            )
            n_triangles += 1
            if _boundary_count([triangle], atoms, source.probe):
                unchecked.append(sorted(by_center[v] for v in triangle))
    return dict(
        subset_ids=[a.source_id for a in subset],
        surface_model_sha256=cage.digest,
        hull_source_sha256=domain.source_digest,
        surface_planes=len(domain.planes),
        checked_triangles=n_triangles,
        uncovered_triangles=unchecked,
        origin_strictly_inside=all(p[3] > 0 for p in domain.planes),
        fully_covered=n_triangles > 0 and not unchecked,
    )


def focused_reference(case: str) -> dict:
    """Certify escape or enclosure independently on the frozen flask geometry."""
    path = STUDIES / 'flask_neck_narrow' / 'focused_reference_protocol.md'
    if sha256(path.read_bytes()).hexdigest() != FOCUSED_PROTOCOL:
        raise ValueError('The focused flask protocol has changed')
    source = fixture(case)
    domain = source.domain
    assert isinstance(domain, HullDomain)
    anchors = _anchors(domain)
    free = {name: point_is_free(source, p) for name, p in anchors.items()}
    axis = {
        a + '_' + b: segment_is_free(source, anchors[a], anchors[b])
        for a, b in [('mid', 'neck'), ('neck', 'tip'), ('mid', 'tip')]
    }
    shell = _surface_coverage(source) if case == 'narrow' else None
    if (
        shell
        and shell['fully_covered']
        and shell['origin_strictly_inside']
        and free['mid']
    ):
        access = 'enclosed'
    elif axis['mid_tip']:
        access = 'open'
    else:
        access = 'unresolved'
    return dict(
        schema='topomt.benchlab.flask-necks.focused-reference/1',
        case=case,
        protocol_sha256=FOCUSED_PROTOCOL,
        pdb_sha256=PDBS[case],
        model_sha256=source.digest,
        probe_nm=PROBE,
        atom_radius_nm=RADIUS,
        atom_count=len(source.atoms),
        axis_nm={k: list(map(str, v)) for k, v in anchors.items()},
        free_anchors=free,
        free_axis=axis,
        closed_surface=shell,
        chamber_access=access,
    )


def observe(case: str, reference_path: Path) -> dict:
    """Check both native backends and the promoted public chamber and mouths."""
    raw = reference_path.read_bytes()
    ref = json.loads(gzip.decompress(raw))
    source = fixture(case)
    focused = ref['schema'] == 'topomt.benchlab.flask-necks.focused-reference/1'
    model_digest = ref['model_sha256'] if focused else ref['physical']['model_sha256']
    if (
        ref['case'] != case
        or ref['pdb_sha256'] != PDBS[case]
        or model_digest != source.digest
    ):
        raise ValueError('The native result must receive the frozen model and probe')
    data, python = _native(source, ref['axis_nm'], 'python')
    rust_data, rust = _native(source, ref['axis_nm'], 'rust')
    receipt = dict(
        schema='topomt.benchlab.flask-necks.observation/1',
        case=case,
        reference_sha256=sha256(raw).hexdigest(),
        scientific_attribution=dict(
            python=data.attribution, rust=rust_data.attribution
        ),
    )
    if python != rust:
        return dict(receipt, status='backend_disagreement', python=python, rust=rust)
    graph = python['graph']
    witnesses_free = all(
        point_is_free(source, point(list(map(Fraction, n['witness_nm']))))
        for n in [*graph['nodes'], *graph['patches'], *graph['seams']]
    )
    if focused:
        anchors = python['anchors']
        checks = {
            k: v == (anchors[k]['fit'] == 'free')
            for k, v in ref['free_anchors'].items()
        }
        access = ref['chamber_access']
        axis_agrees = not ref['free_axis']['mid_tip'] or (
            len({a['component_id'] for a in anchors.values()}) == 1
            and all(
                a['fit'] == 'free' and a['access'] == 'open' for a in anchors.values()
            )
        )
        return dict(
            receipt,
            status='measured',
            anchor_checks=checks,
            chamber_agrees=checks['mid']
            and axis_agrees
            and access == anchors['mid']['access'],
            witnesses_free=witnesses_free,
            native=python,
        )
    return dict(
        receipt,
        status='measured',
        witnesses_free=witnesses_free,
        native=python,
        **compare_incidence(ref['physical'], python),
    )


def compare_incidence(physical: dict, observation: dict) -> dict:
    """Compare the saved whole-hull and anchored native incidence."""
    native = observation['anchors']
    graph = observation['graph']
    expected = physical['locations']
    anchor_checks = {
        name: p['free'] == (native[name]['fit'] == 'free')
        and (
            not p['free']
            or native[name]['openings'] is not None
            and len(native[name]['openings']) == len(physical['incidence'][p['region']])
        )
        for name, p in expected.items()
    }
    free = [name for name, p in expected.items() if p['free']]
    membership_agrees = all(
        (expected[a]['region'] == expected[b]['region'])
        == (native[a]['component_id'] == native[b]['component_id'])
        for a, b in combinations(free, 2)
    )
    return dict(
        anchor_checks=anchor_checks,
        anchor_membership_agrees=membership_agrees,
        chamber_agrees=anchor_checks['mid'] and membership_agrees,
        incidence_agrees=(
            sorted(len(c['opening_ids']) for c in graph['components'])
            == sorted(map(len, physical['incidence'].values()))
        ),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=tuple(PDBS))
    parser.add_argument('output', type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--observe-reference', type=Path)
    mode.add_argument('--focused', action='store_true')
    mode.add_argument('--verify-proposal', type=Path)
    args = parser.parse_args()
    _write(
        args.output,
        observe(args.case, args.observe_reference)
        if args.observe_reference
        else (
            focused_reference(args.case)
            if args.focused
            else reference(
                args.case,
                proof=json.loads(gzip.decompress(args.verify_proposal.read_bytes()))
                if args.verify_proposal
                else None,
            )
        ),
    )
