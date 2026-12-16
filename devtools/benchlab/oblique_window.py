"""Test the frozen oblique passage with two transverse supports and three probes."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab import atomic_junction_reference as grid
from devtools.benchlab import route_escape_study as prior
from devtools.benchlab import slab_reference, window_directions
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.route_escape import Station, _dot, _primitive
from devtools.benchlab.section_opening_study import _locate
from devtools.benchlab.section_openings import Sections
from devtools.benchlab.slab_exits import SlabExits
from devtools.reference_validator.model import Model, point, record_digest
from devtools.reference_validator.verify._interval import _exact, _sqrt
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt._ackredit import attributed
from topomt.dfnd.data import DFNDData

ROOT = prior.ROOT / 'devguide'
PLAN = ROOT / 'DFND/oblique_window_protocol.md'
FOLDER = ROOT / 'evidence/dfnd_oblique_window_v1'
PROTOCOL = 'd4eb44d93c73630fce08f981c4c98018017846093a75bece3571d2a0c56d9aed'
SOURCE = 'f8065ebae820ea479619674ce54879746b81e1865d81fb0775d22e931a17faa5'
STEP = F(1, 4)


def _xyz(v):
    return point([F(x) * STEP for x in v])


def inputs() -> tuple[list[Model], dict]:
    """Load the fixed dyadic lattice with its three query radii in nm."""
    raw = (FOLDER / 'input.json').read_bytes()
    if (
        sha256(raw).hexdigest() != SOURCE
        or sha256(PLAN.read_bytes()).hexdigest() != PROTOCOL
    ):
        raise ValueError('Different input or predictions')
    cfg = json.loads(raw)
    holes = grid.vacant_sites(cfg['vacant_segments'])
    return [
        grid.lattice_model(dict(cfg, probe_radius_nm=r), holes, SOURCE)
        for r in cfg['probe_radii_nm']
    ], cfg


def rho(model: Model) -> F:
    """Return the expanded radius in lattice steps."""
    return (model.atoms[0].radius + model.probe) / STEP


def edge(model: Model):
    """Bound the protrusion of the north window past the last vacant site."""
    return (_exact(1) - _sqrt(2 * rho(model) ** 2 - 1, 128)) / _exact(2)


def diagonal(level: F) -> tuple:
    """Return the station in nm for a specified x + 3y/4 in lattice units."""
    return _xyz((level * 16 / 25, level * 12 / 25, 0))


def witness(level: F) -> list[tuple]:
    """Follow an oblique plane to the window, adjusting height near the lip."""
    end = level - F(3, 2)
    via = [_xyz((-1, (level + 1) * 4 / 3, 0))] if end < -1 else []
    return [diagonal(level), *via, _xyz((end, 2, max(0, -1 - end)))]


def _clear(model, p, n, half, path):
    if (
        path[0] != p
        or any(abs(_dot(q, n) - _dot(p, n)) > half for q in path)
        or not all(segment_is_free(model, a, b) for a, b in pairwise(path))
    ):
        raise ValueError('Invalid path witness')


def _trials(cfg):
    for label in cfg['levels']:
        yield label, diagonal(F(label)), (4, 3, 0), 5
    for sign, label in ((-1, 'west'), (1, 'east')):
        yield label, _xyz((sign * F(23, 8), 0, 0)), (1, 0, 0), 1


def _expected(label, d, half, tips, p):
    if label in tips:
        return [p, tips[label]] if half else []
    level = min(F('1.25'), F(label) + half / STEP / 4)
    offset = F(1, 2) - level
    if offset >= d.upper:
        return []
    if offset >= d.lower:
        raise ValueError('Indeterminate aperture interval')
    return [p, *witness(level)] if level != F(label) else witness(level)


@attributed('geometry', route='benchlab', retain=False)
def passages(model: Model, cfg: dict) -> dict:
    """Match physical openings, cuts, independent paths and dry interfaces."""
    route = list(map(_xyz, cfg['path_in_steps']))
    if not all(segment_is_free(model, a, b) for a, b in pairwise(route)):
        raise ValueError('Transit path is blocked')
    proof = prior.topology_certificate(model)
    solver = prior.CellSections(model, proof)
    network, raw = prior.native_result(model, backend='python')
    topography = prior._topography_from_dfnd_result(None, network, raw)
    data = getattr(topography, 'dfnd')
    prior._check_model(data, model)
    graph = data.dfn.region_graph
    prior._check_public(topography, graph)
    counts = prior.check_witness_partitions(graph, solver.checker)
    (parent,) = (f for f in topography.values() if f.feature_type != 'mouth')
    depth = topography.get_feature_depth_profile(parent.feature_id)
    tips = {name: _xyz(tip) for name, tip in cfg['mouth_centers'].items()}
    ids = {name: _locate(data, q) for name, q in tips.items()}
    names = {i: k for k, i in ids.items()}
    actual = dict(prior._checked(solver, tips.values()))
    physical = {i: actual[tips[k]] for i, k in names.items()}
    if (
        len(names) != 3
        or len(set(physical.values())) != 3
        or names.keys() != depth['openings'].keys()
    ):
        raise ValueError('Incomplete opening map')
    owners = {}

    def locate(q):
        if q not in owners:
            owners[q] = _locate(data, q)
        return owners[q]

    sections = Sections(model, graph, set(names))
    restricted = SlabExits(model, locate)
    d = edge(model)
    rows = {}
    for label, p, n, scale in _trials(cfg):
        targets = sections.points(p, n)
        found = sections.connect(p, n, targets)
        for i, path in found.items():
            _clear(model, p, n, 0, [p, *path])
            if locate(path[-1]) != i:
                raise ValueError('Wrong target owner')
        result: dict = dict(
            point_nm=list(map(str, p)),
            normal=list(n),
            carriers=sorted(names[i] for i in sections.carriers(p, n)),
            intersects=sorted(names[i] for i in targets),
            paths={
                names[i]: [list(map(str, q)) for q in path] for i, path in found.items()
            },
        )
        if label not in tips:
            result['horizontal'] = Station(model, p).shoot((-3, 4, 0)) is not None
        for kind, half in [
            ('plane', F()),
            ('slab', F(cfg['slab_half_width_nm']) * scale),
        ]:
            stations = {'p': p}
            part = restricted.cut(stations, n, half)
            slab_reference.verify(solver, stations, n, half, part, physical)
            reached = part['reachable']['p']
            if not half:
                present = {i for piece in part['parts'] for i in piece['openings']}
                if targets.keys() != present or not found.keys() <= set(reached):
                    raise ValueError('Unmatched presence or targeted witness')
            elif sections.slab_targets(p, n, half).keys() != {
                i for piece in part['parts'] for i in piece['openings']
            }:
                raise ValueError('Wrong slab intersections')
            expected = _expected(label, d, half, tips, p)
            if expected:
                _clear(model, p, n, half, expected)
            if set(reached) != ({locate(expected[-1])} if expected else set()):
                raise ValueError(f'Unexpected {kind} access at {label}')
            result[kind] = sorted(names[i] for i in reached)
        rows[label] = result
    if any(physical[owners[q]] != k for q, k in prior._checked(solver, owners)):
        raise ValueError('Incorrect crossing identity')
    return dict(
        model_sha256=model.digest,
        topology_sha256=record_digest(proof),
        probe_nm=str(model.probe),
        counts=counts,
        cuts=rows,
        public=dict(
            parent=parent.feature_type,
            scope=parent.classification['scope'],
            key=depth['component_key'],
            result=depth['result_key'],
        ),
        physical={
            k: dict(id=i, reference=physical[i], mouth=depth['openings'][i]['mouth_id'])
            for k, i in ids.items()
        },
        dry=window_directions.banks(model, data),
        scientific_attribution=data.attribution,
    )


def slab_trials(model: Model, data: DFNDData, cfg: dict, *, patches_only: bool) -> dict:
    """Try direct segments to stored patches, optionally adding three cuts.

    A missing segment leaves access unresolved. Use the physical IDs from
    the received graph so each successful target already carries its owner.
    """
    prior._check_model(data, model)
    graph = data.dfn.region_graph
    if len(graph['components']) != 1:
        raise ValueError('The window requires one parent')
    ids = {o['id'] for o in graph['openings']}
    if patches_only:
        existing = [
            (o['id'], prior._decode(graph['patches'][j]['witness_nm']))
            for o in graph['openings']
            for j in o['patch_ids']
        ]
    else:
        screen = Sections(model, graph, ids)
    rows: dict[str, dict] = {}
    for label, p, n, scale in _trials(cfg):
        half = F(cfg['slab_half_width_nm']) * scale
        rows[label] = {}
        if patches_only:
            options = [
                (i, q) for i, q in existing if abs(_dot(n, q) - _dot(n, p)) <= half
            ]
        else:
            options = list(screen.points(p, n).items())
            for i, samples in screen.slab_targets(p, n, half).items():
                options.extend((i, q) for _, q in samples)
        if not options:
            continue
        station = Station(model, p)
        for i, q in options:
            if i in rows[label]:
                continue
            ray = _primitive(tuple(x - y for x, y in zip(q, p, strict=True)))
            if station.shoot(ray) == q:
                rows[label][i] = q
    return rows


def survey() -> dict:
    """Run each strict query and sample matched angular views at fixed stations."""
    models, cfg = inputs()
    rows = []
    for m in models:
        rows.append(passages(m, cfg))
        print('checked', m.probe, 'nm', flush=True)
    for key in cfg['levels']:
        for h in (16, 32):
            samples = window_directions.sky(
                models, diagonal(F(key)), h, F(cfg['slab_half_width_nm'])
            )
            for row, sample in zip(rows, samples, strict=True):
                row['cuts'][key][f'grid_{h}'] = sample
    return dict(
        schema='topomt.benchlab.oblique-window/1',
        source_sha256=SOURCE,
        protocol_sha256=PROTOCOL,
        profiles=rows,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new destination')
    _write(args.output, survey())
