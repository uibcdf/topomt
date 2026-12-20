"""Verify two tied wall passes and a shorter interior bypass on one strict DFN."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import ceil
from pathlib import Path
from typing import Literal

from devtools.benchlab.aperture import Sections
from devtools.benchlab.corridor_path import measure, trace
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import native_result
from devtools.benchlab.shape_study import locate
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.context import CheckedTopology
from topomt import pyunitwizard as puw
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.region_walls import _cell_walls
from topomt.dfnd.data import DFNDData
from topomt.dfnd.region_graph import _probe_atlas

CASE = Path(__file__).resolve().parents[2] / (
    'docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass'
)
INPUT = '27e198bdebdaf0de91fc8ff742c4815ff7192f3004c8ed08176942466352ce3f'
PROTOCOL = '0b482eb1268ccb07c3d0bc93be307e1bc946dfc887de486c74f67f4b8a99cacc'
REFERENCE = 'dc0153b774dca43a7eb23b83c25e580ff833f79c69e107ce7b3ab778a7ade131'
SIDES = {'north': 1, 'south': -1}
INVENTORY = {'closed': 0, 'open': 2, 'full': 1}


def _read(name: str, digest: str) -> bytes:
    raw = (CASE / name).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f'The frozen surface-pass study changed: {name}')
    return raw


def fixture() -> tuple[Model, dict]:
    """Return the frozen ball model and its decoded lattice parameters."""
    src = json.loads(_read('input_v1.json', INPUT))
    _read('protocol.md', PROTOCOL)
    unit = F(src['lattice_unit_nm'])
    floor_x, floor_y = src['floor_x'], src['floor_y']
    z = src['roof_center_height']
    floor = [
        (x, y, 0)
        for x in floor_x
        for y in floor_y
        if [x, y] not in src['removed_floor_sites']
    ]
    roof = [
        (x, y, z) for x in (floor_x[0], floor_x[-1]) for y in (floor_y[0], floor_y[-1])
    ]
    atoms = tuple(
        Atom(
            i,
            point([unit * x for x in xyz]),
            unit * F(src[f'{role}_radius_lattice_units']),
        )
        for i, (role, xyz) in enumerate(
            [('floor', xyz) for xyz in floor] + [('roof', xyz) for xyz in roof]
        )
    )
    hull = Box(
        point((unit * floor_x[0], unit * floor_y[0], 0)),
        point((unit * floor_x[-1], unit * floor_y[-1], unit * z)),
    )
    if not set(hull.vertices) <= {a.center for a in atoms}:
        raise ValueError('The center hull differs from the box')
    return Model(atoms, unit * F(src['probe_lattice_units']), hull, INPUT), src


def _stations(a: F, b: F, step: F) -> list[F]:
    n = ceil(abs(b - a) / step)
    return [a + (b - a) * F(i, n) for i in range(n + 1)]


def _above_square_root(squared: F) -> F:
    whole = 2**32
    return F(ceil(_sqrt(squared, 64).upper * whole), whole)


def _floor_squared(model, x, y):
    powers = {
        atom.source_id: (atom.radius + model.probe) ** 2
        - (x - atom.center[0]) ** 2
        - (y - atom.center[1]) ** 2
        for atom in model.atoms
        if atom.center[2] == 0
    }
    maximum = max(powers.values())
    return maximum, sorted(i for i, q in powers.items() if q == maximum)


def _lifted(x, y, model, unit, src):
    x, y = unit * x, unit * y
    h2, owners = _floor_squared(model, x, y)
    z = _above_square_root(h2) + unit * F(src['wall_lift'])
    return point((x, y, z)), owners


def _surface(model, unit, src, sign):
    y = F(sign, 2)
    step = F(src['wall_step'])
    xy = [(-1, q) for q in _stations(F(0), y, step)[:-1]]
    xy.extend((x, y) for x in _stations(F(-1), F(1), step)[:-1])
    xy.extend((1, q) for q in _stations(y, F(0), step))
    return [_lifted(x, y, model, unit, src)[0] for x, y in xy]


def _bypass(model, unit, src):
    radius = unit * F(src['bypass_radius'])
    path = [
        point((unit * x, 0, _above_square_root(radius**2 - (unit * x) ** 2)))
        for x in _stations(F(-1), F(1), F(src['bypass_step']))
    ]
    for end, sign in ((0, -1), (-1, 1)):
        path[end] = _lifted(sign, 0, model, unit, src)[0]
    return path


def witnesses(model: Model, src: dict) -> dict:
    """Prove the route lengths and height separation before building the DFN."""
    unit = F(src['lattice_unit_nm'])
    low, high = [unit * F(src[f'{name}_cap']) for name in ('closed', 'open')]
    saddle2 = unit**2 * F(21, 16)
    top = unit * F(5, 4)
    if not (low**2 < saddle2 < high**2 < top**2):
        raise ValueError('The section bounds must bracket both wall passes')
    # All routes lie under this height, leaving the roof spheres out of the wall proof.
    if any(
        a.center[2] - a.radius - model.probe <= max(top, high)
        for a in model.atoms
        if a.center[2]
    ):
        raise ValueError('A roof ball could join the floor')
    routes = {name: _surface(model, unit, src, side) for name, side in SIDES.items()}
    routes['bypass'] = _bypass(model, unit, src)
    left, right = routes['bypass'][0], routes['bypass'][-1]
    if any((path[0], path[-1]) != (left, right) for path in routes.values()):
        raise ArithmeticError('Routes do not have the same endpoints')
    # Any path below the cap must cross x=0 with this minimum |y|
    # and minimum z. Both required displacements are positive.
    min_rise = _sqrt(saddle2, 96).lower - left[2]
    lower = 2 * _sqrt(unit**2 + top**2 - high**2 + min_rise**2, 96).lower
    measured = {}
    for name, path in routes.items():
        (crossing,) = [p for p in path if p[0] == 0]
        result = measure(model, path)
        is_bypass = name == 'bypass'
        if (
            not result['clear']
            or not is_bypass
            and max(p[2] for p in path) > high
            or is_bypass
            and (crossing[2] <= high or F(result['length_nm'][1]) >= lower)
        ):
            raise ArithmeticError(f'The fixed {name} route failed its physical bounds')
        result.update(
            crossing_nm=list(map(str, crossing)), cap_patch=None if is_bypass else name
        )
        measured[name] = result
    if max(p[2] for path in routes.values() for p in path) >= min(
        a.center[2] - a.radius - model.probe for a in model.atoms if a.center[2]
    ):
        raise ArithmeticError('A route could touch a roof site')
    return dict(
        cap_sections=INVENTORY,
        routes=measured,
        capped_length_lower_nm=str(lower),
        saddle_height_nm=list(
            map(str, (_sqrt(saddle2, 96).lower, _sqrt(saddle2, 96).upper))
        ),
    )


def reference() -> dict:
    """Resolve the full-hull inventory with the independent power-cell checker."""
    model, src = fixture()
    analytic = witnesses(model, src)
    checked = CheckedTopology(model, topology_certificate(model))
    paths = {key: row['points_nm'] for key, row in analytic['routes'].items()}
    start, end = [
        point(list(map(F, v))) for v in (paths['north'][0], paths['north'][-1])
    ]
    query = checked.query_anchors(
        anchors={'left': start, 'right': end}, pairs=[('left', 'right')]
    )
    if not query['pairs'][0]['connected']:
        raise ArithmeticError(
            'The power-cell reference cannot recover the checked passage'
        )
    return dict(
        schema='topomt.benchlab.surface-pass-reference/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        model_sha256=model.digest,
        certificate_sha256=query['topology_certificate_sha256'],
        inventory=[checked.result[k] for k in ('n_components', 'n_boundary_patches')],
        **analytic,
    )


def read_reference() -> dict:
    """Receive the recorded independent result using its input/protocol identity."""
    saved = json.loads(gzip.decompress(_read('reference_v1.json.gz', REFERENCE)))
    if (saved['input_sha256'], saved['protocol_sha256']) != (INPUT, PROTOCOL):
        raise ValueError('The reference belongs to a different protocol')
    return saved


def _sections(model, src, record):
    domain = model.domain
    assert isinstance(domain, Box)
    unit = F(src['lattice_unit_nm'])
    centers = {
        name: point(list(map(F, row['crossing_nm'])))
        for name, row in record['routes'].items()
    }
    result = {}
    for name, count in record['cap_sections'].items():
        # The virtual cap changes only the integration domain.
        cap = domain.upper[2] if name == 'full' else F(src[f'{name}_cap']) * unit
        section_model = replace(
            model, domain=Box(domain.lower, point((*domain.upper[:2], cap)))
        )
        cut = Sections(section_model).cut(point((0, 0, 0)), point((1, 0, 0)))
        located = {k: cut.locate(p) for k, p in centers.items() if p[2] <= cap}
        if (
            len(cut.parts) != count
            or len(set(located.values())) != count
            or None in located.values()
        ):
            raise ArithmeticError(
                'The aperture does not match the independent wall prediction'
            )
        result[name] = dict(
            cap_nm=str(cap),
            aperture_count=len(cut.parts),
            routes=located,
            area_nm2=[[str(p.area.lower), str(p.area.upper)] for p in cut.parts],
        )
    return result


def _wall_support(model, data, src):
    unit = F(src['lattice_unit_nm'])
    graph = data.dfn.region_graph
    atlas = _probe_atlas(data.network, data.dfn.query.probe_radius, 'python')
    cell_by_id = {row['tetrahedron_id']: row for row in graph['cells']}

    @cache
    def walls(tid):
        raw = tuple(map(int, data.network.tetra_atoms[tid]))
        ids = tuple(sorted(raw))
        return _cell_walls(atlas, ids, graph, cell_by_id[tid]['region_ids'])

    samples = {'left_basin': (F(-33, 32), 0), 'right_basin': (F(33, 32), 0)}
    for name, side in SIDES.items():
        for bank in (-1, 1):
            # Approach the tie on both sides using interior points of the
            # two spherical wall patches, where the source atom is unique.
            samples[f'{name}_{bank:+d}'] = (
                F(1, 1024),
                side * (F(1, 2) + F(bank, 1024)),
            )
    result = {}
    source = list(map(int, data.network.atom_indices_map))
    for name, xy in samples.items():
        p, (wall_atom,) = _lifted(*xy, model, unit, src)
        site = source.index(wall_atom)
        located = locate(data, p)
        areas = {
            rid: list(map(str, bounds[site]))
            for tid in located['tetrahedron_ids']
            for rid, bounds in walls(tid).items()
            if rid in located['region_ids'] and site in bounds and bounds[site][0] > 0
        }
        if not areas:
            raise ArithmeticError(f'No positive wall support at {name}')
        result[name] = dict(
            atom=wall_atom,
            point_nm=list(map(str, p)),
            regions=sorted(areas),
            region_wall_areas_nm2=areas,
        )
    return result


def _depth_support(data, passage):
    left, right = (set(passage[end]['region_ids']) for end in ('start', 'end'))
    tree = data.analyze_component(passage['start']['component_id']).bottom_up()
    for cut in tree['levels']:
        for group in cut['groups']:
            members = set(group['region_ids'])
            if members & left and members & right:
                return dict(
                    endpoint_depths=[
                        sorted({tree['depths'][rid] for rid in end})
                        for end in (left, right)
                    ],
                    first_common_level=cut['depth'],
                    first_common_group=group,
                    depths=tree['depths'],
                    levels=tree['levels'],
                )
    raise ArithmeticError('The depth tree omits a reachable endpoint pair')


def observe(record: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Bind the wall passes and bypass to full-graph supports on one mesh."""
    model, src = fixture()
    if record['model_sha256'] != model.digest:
        raise ValueError('The reference geometry differs from the native fixture')
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    data = getattr(topo, 'dfnd', None)
    if not isinstance(data, DFNDData) or data.dfn.region_graph is None:
        raise ArithmeticError('The public parent lost its captured strict graph')
    graph = data.dfn.region_graph
    inventory = [len(graph[key]) for key in ('components', 'openings')]
    if inventory != record['inventory']:
        raise ArithmeticError('The DFN inventory differs from the power-cell reference')
    paths = {
        name: [point(list(map(F, p))) for p in row['points_nm']]
        for name, row in record['routes'].items()
    }
    ends = [
        puw.quantity(list(p), 'nm') for p in (paths['north'][0], paths['north'][-1])
    ]
    passage = topo.get_point_passage(*ends, backend=backend)
    if passage['status'] != 'connected':
        raise ArithmeticError(
            'The DFN cannot connect the independently checked basin centers'
        )
    return dict(
        model_sha256=model.digest,
        inventory=inventory,
        graph_route={k: passage[k] for k in ('status', 'route')},
        depth_tree=_depth_support(data, passage),
        sections=_sections(model, src, record),
        traces={name: trace(model, data, path) for name, path in paths.items()},
        wall_support=_wall_support(model, data, src),
        source_attribution=data.attribution,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('reference', 'observe'))
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    cli = parser.parse_args()
    _write(
        cli.output,
        reference()
        if cli.stage == 'reference'
        else observe(read_reference(), backend=cli.backend),
    )
