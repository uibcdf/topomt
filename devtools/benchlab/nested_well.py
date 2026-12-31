"""Independent exclusion and entry tests below the nominal bowl floor."""

import json
from dataclasses import replace
from fractions import Fraction as F
from itertools import product
from math import lcm
from pathlib import Path

from devtools.benchlab.catalog_topology import _check_public, _received_model, run_pdb
from devtools.benchlab.depression_sections import Sections, source_models
from devtools.benchlab.escape_cover import _bounds
from devtools.benchlab.synthetic_inventory import CATALOG
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify.geometry import _squared
from topomt import pyunitwizard as puw

CASE = 'pathological_pocket_in_pocket'


def covered_below(model: Model, height: F, *, budget: int = 25001) -> dict:
    """Cover the entire bounding slab with expanded spheres, or abstain."""
    if len({a.radius for a in model.atoms}) != 1 or not 1 <= budget <= 100_000:
        raise ValueError('Expected uniform atoms and a bounded work request')
    radius = model.atoms[0].radius + model.probe
    levels = 14
    scale = (
        lcm(
            height.denominator,
            radius.denominator,
            *(x.denominator for a in model.atoms for x in a.center),
        )
        << levels
    )
    sites = [tuple(int(x * scale) for x in a.center) for a in model.atoms]
    radius2 = int(radius * scale) ** 2
    x, y, z = [(min(u), max(u)) for u in zip(*sites, strict=True)]
    ceiling = int(height * scale)
    if not z[0] < ceiling <= z[1]:
        raise ValueError('Requested height outside the center bounds')
    pending: list[tuple] = [((x, y, (z[0], ceiling)), sites, 0)]
    boxes = 1
    leaves = 0
    while pending:
        cell, parents, depth = pending.pop()
        far, candidates = _bounds(cell, parents)
        if far <= radius2:
            leaves += 1
            continue
        if depth == levels or boxes + 8 > budget:
            return dict(status='unresolved', boxes=boxes)
        halves = [((lo, (lo + hi) // 2), ((lo + hi) // 2, hi)) for lo, hi in cell]
        pending.extend((child, candidates, depth + 1) for child in product(*halves))
        boxes += 8
    if 8 * leaves != 7 * boxes + 1:
        raise ArithmeticError('Incomplete octree')
    return dict(status='covered', boxes=boxes, leaves=leaves, height_nm=str(height))


def free_cube(model: Model, center: tuple, half: F) -> F:
    """Prove the cube lies in a hull-inscribed octahedron and misses every ball."""
    if half <= 0:
        raise ValueError('Expected a positive half-width')
    hull = Sections(model)
    for i, x in enumerate(center):
        lo, hi = hull.ends(center, i)
        if x - 3 * half < lo or x + 3 * half > hi:
            raise ValueError('Octahedron exceeds the center hull')
    for atom in model.atoms:
        distance2 = sum(
            max(0, abs(x - y) - half) ** 2
            for x, y in zip(center, atom.center, strict=True)
        )
        if distance2 <= (atom.radius + model.probe) ** 2:
            raise ValueError('Possible contact inside the cube')
    return (2 * half) ** 3


def controls(model: Model) -> dict:
    """Compare all positions at or below 10 Å with one route to 6 Å."""
    lower = covered_below(model, F(1))
    probe = F('0.08')
    if model.interpretation == 'received_binary64_nm':
        probe = F(puw.get_value(puw.quantity(0.8, 'angstroms'), to_unit='nm'))
    small = replace(model, probe=probe)
    station = point((0, 0, F('0.6')))
    floor, roof = Sections(small).ends(station, 2)
    if not floor < station[2] < roof:
        raise ArithmeticError('Station outside the hull interval')
    power = min(
        _squared(a.center, point((0, 0, min(roof, max(a.center[2], station[2])))))
        - (a.radius + probe) ** 2
        for a in small.atoms
    )
    if power <= 0:
        raise ArithmeticError('Smaller probe meets an atom along the route')
    volume = free_cube(small, point((0, 0, F('0.95'))), F('0.01'))
    return dict(
        lower=lower,
        station_nm=list(map(str, station)),
        roof_nm=str(roof),
        between_cuts_nm3=str(volume),
        small_model_sha256=small.digest,
        clearance_power_nm2=str(power),
        small_probe_nm=str(probe),
    )


def study(catalog: Path = CATALOG) -> dict:
    """Check two transverse separators on the same captured small-probe feature."""
    decimal, received = source_models(CASE)
    a, b = controls(decimal), controls(received)
    if any(r['lower']['status'] != 'covered' for r in (a, b)):
        raise ArithmeticError('Lower slab requires more work')
    topo = run_pdb(catalog / f'{CASE}.pdb', 0.8, backend='rust')
    if (
        _received_model(topo.dfnd, received.source_sha256).digest
        != b['small_model_sha256']
    ):
        raise ArithmeticError('Different small-probe model')
    graph = topo.dfnd.dfn.region_graph
    families = dict(_check_public(topo, graph))
    pos = puw.quantity(list(map(F, b['station_nm'])), 'nm')
    (sample,) = topo.get_probe_access_profile(pos)['samples']
    if sample['access'] != 'open' or len(sample['openings']) != 1:
        raise ArithmeticError('Expected a single opening from the lower station')
    fid = sample['feature_id']
    (oid,) = sample['openings']
    cuts = []
    for height in (F(1), F('0.9')):
        section = topo.get_feature_section_partition(
            fid, puw.quantity([0, 0, height], 'nm'), (0, 0, 1)
        )
        sides = {
            part['side']: list(part['opening_ids'])
            for part in section['parts'].values()
        }
        if (
            section['status'] != 'separating'
            or len(section['portals']) != 1
            or len(section['parts']) != 2
            or sides != {'negative': [], 'positive': [oid]}
        ):
            raise ArithmeticError('The cut does not isolate the lower part')
        cuts.append(
            dict(
                height_nm=str(height),
                status=section['status'],
                portals=1,
                openings=sides,
            )
        )
    return dict(
        schema='topomt.benchlab.nested-well/1',
        case=CASE,
        pdb_sha256=received.source_sha256,
        decimal=a,
        received=b,
        feature_id=fid,
        mouth_id=sample['openings'][oid]['mouth_id'],
        families=families,
        local_regions=len(graph['nodes']),
        cuts=cuts,
    )


if __name__ == '__main__':
    print(json.dumps(study(), sort_keys=True, indent=2))
