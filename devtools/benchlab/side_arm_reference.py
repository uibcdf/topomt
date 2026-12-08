"""Independent all-atom references for a capped side arm and its return passage."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

from devtools.benchlab.atomic_junction_reference import (
    LAB,
    lattice_model,
    vacancy_corridors,
    vacancy_cut,
    vacant_sites,
)
from devtools.reference_validator.model import Model, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free

BLIND = LAB / 'channel_with_blind_side_arm'
REJOINED = LAB / 'channel_with_rejoining_side_arm'
STATES = ('blind', 'rejoined', 'blind_left_blocked', 'rejoined_left_blocked')
INPUT_SHA = '689374bd03a6e6bea82e3b2ba83bc09be056e1e13fa4d11806887963fbf657e4'
PROTOCOL_SHA = 'cc628cacf599c1fa8b463638946a214eb8f3cba8d81bf8fd552ff41b3e352747'
PAIRS = [('west', 'east'), ('distal', 'west'), ('distal', 'east')]


def fixture(state: str) -> tuple[Model, dict, set]:
    """Construct one input state with source IDs shared by the entire matched set."""
    raw = (BLIND / 'input_v1.json').read_bytes()
    if (
        sha256(raw).hexdigest() != INPUT_SHA
        or sha256((BLIND / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL_SHA
    ):
        raise ValueError('The frozen fixture or its study protocol has changed')
    cfg = json.loads(raw)
    holes = vacant_sites(cfg['vacant_segments'])
    for name in cfg['occupied_gates'][state]:
        holes.remove(tuple(cfg['gate_sites'][name]))
    digest = record_digest(dict(input_sha256=INPUT_SHA, state=state))
    return lattice_model(cfg, holes, digest), cfg, holes


def _section(model, cfg, spacing):
    y = cfg['transverse_y']
    x_max, _, z_max = cfg['half_grid']
    gates = {tuple(site): name for name, site in cfg['gate_sites'].items()}
    occupied = {tuple(x / spacing for x in a.center): a.source_id for a in model.atoms}
    expanded = model.atoms[0].radius + model.probe
    if not spacing**2 / 2 < expanded**2 < spacing**2:
        raise ValueError('A section square or its axial clearance is unverified')
    covered, windows = [], []
    for x, z in product(range(-x_max, x_max + 1), range(-z_max, z_max + 1)):
        site = x, y, z
        if site in occupied:
            covered.append(occupied[site])
        else:
            neighbors = [(x - 1, y, z), (x + 1, y, z), (x, y, z - 1), (x, y, z + 1)]
            if not all(s in occupied for s in neighbors) or not point_is_free(
                model, point([k * spacing for k in site])
            ):
                raise ValueError(
                    'The radial window proof requires four occupied neighbors and a free center'
                )
            windows.append(gates[site])
    return dict(
        y_nm=str(y * spacing), covered_tile_atoms=covered, windows=sorted(windows)
    )


def _winding(cfg, spacing, model):
    x, y = cfg['solid_column_xy']
    h = cfg['half_grid'][2]
    column = {tuple(k / spacing for k in a.center) for a in model.atoms}
    if (
        not all((x, y, z) in column for z in range(-h, h + 1))
        or model.atoms[0].radius + model.probe <= spacing / 2
    ):
        raise ValueError('The winding axis must be blocked from hull to hull')
    direct, side = cfg['direct_path'], cfg['side_path']
    if direct[0] != side[0] or direct[-1] != side[-1]:
        raise ValueError('The two axial paths must form a closed curve')
    loop = side + direct[-2::-1]
    winding = 0
    for a, b in pairwise(loop):
        if (a[1] <= y < b[1]) or (b[1] <= y < a[1]):
            crossing = a[0] + Fraction(y - a[1], b[1] - a[1]) * (b[0] - a[0])
            if crossing > x:
                winding += 1 if b[1] > a[1] else -1
    return abs(winding)


def reference(state: str) -> dict:
    """Certify the full hull, transverse windows, named paths and cut arm incidence."""
    model, cfg, holes = fixture(state)
    spacing = Fraction(cfg['spacing_nm'])

    def xyz(site):
        return point([k * spacing for k in site])

    adj, diagonals = vacancy_corridors(model, holes, spacing)
    anchors = {n: xyz(site) for n, site in cfg['anchors'].items()}
    roots = {n: tuple(cfg['anchors'][n + '_root']) for n in ('left', 'right')}
    roots = {n: s for n, s in roots.items() if len(adj[s]) == 3}
    tips = {n: tuple(cfg['anchors'][n]) for n in ('west', 'east')}
    pieces = []
    if roots:
        for piece in vacancy_cut(adj, list(roots.values()), tips):
            pieces.append(
                dict(
                    sites=piece['sites'],
                    mouths=piece['mouths'],
                    roots=[list(roots)[i] for i in piece['junctions']],
                    distal=cfg['anchors']['distal'] in piece['sites'],
                )
            )
    paths = {
        name: all(
            segment_is_free(model, xyz(a), xyz(b))
            for a, b in pairwise(cfg[name + '_path'])
        )
        for name in ('direct', 'side')
    }
    checked = CheckedTopology(model, topology_certificate(model))
    query = checked.query_anchors(anchors=anchors, pairs=PAIRS)
    return dict(
        state=state,
        input_sha256=INPUT_SHA,
        protocol_sha256=PROTOCOL_SHA,
        model_sha256=model.digest,
        topology_certificate_sha256=query['topology_certificate_sha256'],
        atom_count=len(model.atoms),
        probe_nm=float(model.probe),
        regions=checked.result['n_components'],
        openings=checked.result['n_boundary_patches'],
        locations=query['locations'],
        plane=_section(model, cfg, spacing),
        cut_pieces=pieces,
        checked_axial_edges=sum(map(len, adj.values())) // 2,
        blocked_diagonal_contacts=diagonals,
        paths=paths,
        winding=_winding(cfg, spacing, model) if all(paths.values()) else None,
        connected={
            '_'.join(key): p['connected']
            for key, p in zip(PAIRS, query['pairs'], strict=True)
        },
        path_certificates={
            '_'.join(key): p['path_certificate']
            for key, p in zip(PAIRS, query['pairs'], strict=True)
            if p['connected']
        },
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('state', choices=STATES)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(reference(args.state), indent=1, sort_keys=True) + '\n'
    )
