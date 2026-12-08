"""Check the atomic lattice junctions independently of the DFN tessellation."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import segment_is_free

LAB = Path(__file__).resolve().parents[2] / 'docs/content/benchlab/synthetic'
DIGESTS = {
    'four_arm_crossing': '79b5d4367299327b413d4672fcf4e31b6dedffc07068e49344dc370459976f81',
    'paired_channel_junctions': '99519e7cd400212e5b32f508ebc8f65e54106019d5ec5d62abfcfdc04f2db340',
}


def vacant_sites(segments: list) -> set[tuple[int, ...]]:
    """Expand inclusive axial vacancy segments in integer lattice units."""
    holes: set[tuple[int, ...]] = set()
    for a, b in segments:
        if sum(x != y for x, y in zip(a, b)) != 1:
            raise ValueError('Vacant segments must follow one lattice axis')
        holes.update(product(*(range(min(x, y), max(x, y) + 1) for x, y in zip(a, b))))
    return holes


def lattice_model(cfg: dict, holes: set, digest: str) -> Model:
    """Preserve the source atom numbering and the exact atomic-center hull."""
    h = cfg['half_grid']
    sites = list(product(*(range(-i, i + 1) for i in h)))
    if not holes.issubset(sites):
        raise ValueError('A vacancy lies outside the lattice')
    if cfg.get('atom_ids') != 'full_lattice_lexicographic':
        sites = [site for site in sites if site not in holes]
    scale = Fraction(cfg['spacing_nm'])
    atoms = tuple(
        Atom(i, point([k * scale for k in site]), Fraction(cfg['atom_radius_nm']))
        for i, site in enumerate(sites)
        if site not in holes
    )
    hull = Box(point([-v * scale for v in h]), point([v * scale for v in h]))
    if not set(hull.vertices) <= {a.center for a in atoms}:
        raise ValueError(
            'Unoccupied bounding corners do not certify the atomic-center hull'
        )
    return Model(
        atoms,
        Fraction(cfg['probe_radius_nm']),
        hull,
        digest,
        interpretation='received_binary64_nm',
    )


def atomic_fixture(case: str) -> tuple[Model, dict, set]:
    """Expand the fixed vacancy segments and preserve exact dyadic input units."""
    raw = (LAB / case / 'input_v1.json').read_bytes()
    if sha256(raw).hexdigest() != DIGESTS[case]:
        raise ValueError('The predeclared atomic fixture has changed')
    cfg = json.loads(raw)
    holes = vacant_sites(cfg['vacant_segments'])
    return lattice_model(cfg, holes, DIGESTS[case]), cfg, holes


def vacancy_corridors(model: Model, holes: set, spacing: Fraction) -> tuple[dict, int]:
    """Check occupied voxel coverage, face-adjacent routes and diagonal contacts."""

    def xyz(site):
        return point([v * spacing for v in site])

    occupied = {tuple(int(k / spacing) for k in atom.center) for atom in model.atoms}
    expanded = model.probe + model.atoms[0].radius
    if 3 * spacing**2 / 4 >= expanded**2 or expanded >= spacing:
        raise ValueError('Occupied voxel coverage or axial free clearance failed')
    adj: dict[tuple[int, ...], set[tuple[int, ...]]] = {v: set() for v in holes}
    diagonal_contacts = 0
    for a, b in combinations(sorted(holes), 2):
        delta = [abs(x - y) for x, y in zip(a, b)]
        if max(delta) > 1:
            continue
        if sum(delta) == 1:
            if not segment_is_free(model, xyz(a), xyz(b)):
                raise ValueError(
                    'A proposed axial transit collides with an expanded atom'
                )
            adj[a].add(b)
            adj[b].add(a)
        else:
            incident = set(product(*(set(pair) for pair in zip(a, b))))
            if not incident & occupied:
                raise ValueError(
                    'A diagonal contact could bypass the face-adjacent corridors'
                )
            diagonal_contacts += 1
    return adj, diagonal_contacts


def vacancy_cut(adj: dict, junctions: list, tips: dict) -> list[dict]:
    """Remove closed junction voxels and return named incidence on the remaining sites."""
    remaining = adj.keys() - set(junctions)
    pieces = []
    while remaining:
        group = {min(remaining)}
        stack = list(group)
        while stack:
            neighbors = (adj[stack.pop()] & remaining) - group
            group.update(neighbors)
            stack.extend(neighbors)
        remaining -= group
        pieces.append(
            dict(
                sites=sorted(map(list, group)),
                mouths=sorted(n for n, v in tips.items() if v in group),
                junctions=[i for i, v in enumerate(junctions) if adj[v] & group],
            )
        )
    return pieces


def reference(case: str) -> dict:
    """Certify the full-hull inventory, named openings and independent spatial cuts."""
    model, cfg, holes = atomic_fixture(case)
    spacing = Fraction(cfg['spacing_nm'])
    expanded = model.probe + model.atoms[0].radius
    adj, diagonal_contacts = vacancy_corridors(model, holes, spacing)
    junctions = [tuple(v) for v in cfg['junction_centers']]
    tips = {name: tuple(v) for name, v in cfg['mouth_centers'].items()}
    pieces = vacancy_cut(adj, junctions, tips)

    def xyz(site):
        return point([v * spacing for v in site])

    checked = CheckedTopology(model, topology_certificate(model))
    anchors = {n: xyz(v) for n, v in tips.items()}
    anchors.update({f'junction_{i}': xyz(v) for i, v in enumerate(junctions)})
    query = checked.query_anchors(anchors=anchors, pairs=[])
    locations = query['locations']
    return dict(
        case=case,
        input_sha256=DIGESTS[case],
        model_sha256=model.digest,
        atoms=len(model.atoms),
        probe_nm=float(model.probe),
        topology_certificate_sha256=query['topology_certificate_sha256'],
        regions=checked.result['n_components'],
        openings=checked.result['n_boundary_patches'],
        anchor_region={n: v['region_id'] for n, v in locations.items()},
        mouth_openings={n: locations[n]['boundary_patch_id'] for n in tips},
        axial_clearance_nm=str(spacing - expanded),
        free_axial_segments=sum(map(len, adj.values())) // 2,
        blocked_diagonal_contacts=diagonal_contacts,
        reference_half_width_nm=str(spacing / 2),
        cut_pieces=pieces,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=DIGESTS)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(reference(args.case), indent=1, sort_keys=True) + '\n'
    )
