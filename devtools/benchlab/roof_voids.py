"""Check whether two mid-column positions account for the extra roof voids."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab import fold_roof_reference as ref
from devtools.benchlab import partly_covered_groove as roof
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.fold_roof_replay import REFERENCE
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.shape_escape_replay import _capacity, _point, _route
from devtools.benchlab.shape_escape_topology import _assign
from devtools.benchlab.shape_study import locate
from devtools.benchlab.well_collar import build_network
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import point_is_free
from topomt.dfnd import DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result

PROTOCOL = 'fcf6ed9b18564c06048d33955e0a78468dff7ed26b111c45fc47fc894615a348'
REPLAY = 'a361447dd889526c4ff054b72e43ecd3af3f4f97b01f5d2c9e3a5a0111477278'
SMALL, LARGE = ref.ROOF_RADII[1:]
COLUMNS = (F(-1.1), F(-0.8), F(-0.5))


def trench() -> Model:
    """Use all 252 original atoms and the complete box."""
    return replace(roof.fixture()[1], probe=LARGE)


def barriers(model: Model) -> dict[str, str]:
    """Cover three whole cross sections using the bottom and top rows."""
    _, y, z = roof._grids(model)
    heights = [z[0], z[-1]]
    bounds = ((y[0], y[-1]), tuple(heights))
    margins = {
        str(c): roof._face_margin(model, (y, heights), 0, c, bounds) for c in COLUMNS
    }
    if min(margins.values()) <= 0:
        raise ValueError('The three transverse planes lack complete coverage')
    return {k: str(v) for k, v in margins.items()}


def check_owners(assigned: dict, regions: dict, parents: set, mouths: set) -> None:
    """Require complete bijections for the parent and aperture inventories."""
    owners = [r['feature_id'] for r in assigned.values()]
    exits = [m for r in assigned.values() for m in r['mouths'].values()]
    if (
        set(regions) != set(assigned)
        or set(owners) != parents
        or len(owners) != len(parents)
        or set(exits) != mouths
        or len(exits) != len(mouths)
        or any(set(assigned[k]['mouths']) != v for k, v in regions.items())
    ):
        raise ArithmeticError('Independent inventory and public owners differ')


def expected_access(name: str, radius: F) -> str:
    """Keep the displaced station and floor-level control separate from the mouth."""
    if name == 'station' or (name == 'exposed' and radius == LARGE):
        return 'excluded'
    if name in ('left', 'right') and radius == LARGE:
        return 'enclosed'
    return 'open'


def _check_cut(model, network, cut, positions, checked):
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=float(model.probe),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        backend='python',
        min_size=0,
        workers=1,
    )
    topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    state, records = _state(topo, raw), topo.to_records()
    graph = data.dfn.region_graph
    if (
        any(state[k] != v for k, v in cut['graph'].items())
        or _check_public(topo, graph) != cut['families']
    ):
        raise ArithmeticError('Different graph or public inventory from first replay')
    observed: list[tuple[str, tuple, str | None, str | None]] = []
    readings = {}
    for name, p in positions.items():
        status = expected_access(name, model.probe)
        if point_is_free(model, p) != (status != 'excluded'):
            raise ArithmeticError(f'Unexpected clearance at {name} for {model.probe}')
        report, sample = _point(topo, list(map(str, p)), status, 'python')
        fid = sample['feature_id']
        observed.append((name, p, fid, None))
        d2 = roof._squared_distance(model, p, p)
        reading = dict(
            point_nm=list(map(str, p)),
            feature_id=fid,
            access=status,
            fit_limit_nm=_capacity(report['fit_limit_interval'], d2),
        )
        if status == 'open':
            path = [p, positions['exposed'], roof._stations(model)['exit']]
            if name == 'exposed':
                path = path[1:]
            bound = ref._limit(model, path)
            reading['exit'] = _route(
                topo, model, sample, bound['path_nm'], bound['limit2']
            )
        readings[name] = reading
    endpoint = roof._stations(model)['exit']
    hit = locate(data, endpoint)
    # The lower point in this column loses fit before the hull point.
    (component,) = [c for c in graph['components'] if c['id'] == hit['component_id']]
    (fid,) = [
        f.feature_id
        for f in topo.values()
        if getattr(f, 'component_key', None) == component['component_key']
        and f.feature_type != 'mouth'
    ]
    opening = _opening(graph, hit)
    mouth = topo.get_feature_depth_profile(fid)['openings'][opening]['mouth_id']
    if mouth is None or not point_is_free(model, endpoint):
        raise ArithmeticError('The hull witness must lie on a free registered mouth')
    observed.append(('exit', endpoint, fid, mouth))
    hull = dict(point_nm=list(map(str, endpoint)), feature_id=fid, mouth=mouth)
    if state != _state(topo, raw) or records != topo.to_records():
        raise ArithmeticError('Changed graph or public records during the follow-up')
    if checked is None:
        if any(r['feature_id'] != fid for k, r in readings.items() if k != 'station'):
            raise ArithmeticError('The two clear detours must share the exposed parent')
        return dict(readings=readings, hull=hull)
    receipt = checked.result
    regions = {r['region_id']: set(r['boundary_patch_ids']) for r in receipt['regions']}
    assigned = _assign(checked, observed)
    parents = {f.feature_id for f in topo.values() if f.feature_type != 'mouth'}
    check_owners(assigned, regions, parents, set(topo.keys()) - parents)
    return dict(readings=readings, hull=hull, assignment=assigned)


def study() -> dict:
    """Test a new pair of witnesses after seeing the complete DFND counts."""
    if (
        not __debug__
        or sha256((ref.ROOT / 'roof_voids_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Run the reserved follow-up with assertions enabled')
    original = _read(ref.ROOT / 'fold_roof_reference_v1.json.gz', REFERENCE)['cases'][
        'covered_groove'
    ]
    replay = _read(ref.ROOT / 'fold_roof_replay_v1.json.gz', REPLAY)
    large = trench()
    if original['model_sha256'] != replace(large, probe=ref.ROOF_RADII[0]).digest:
        raise ValueError('Different roof input from first replay')
    # Five hull walls and the region above the two positions are sealed
    # already at 1.2 angstroms. Close the three transverse sheets at 1.52.
    roof.strip_reference(*roof.fixture())
    margins = barriers(large)
    exposed = roof._stations(large)['exposed_station']
    positions = {
        k: point(((x + y) / 2, *exposed[1:]))
        for k, (x, y) in zip(('left', 'right'), pairwise(COLUMNS), strict=True)
    }
    positions.update(
        exposed=exposed,
        station=point(list(map(F, original['anchors']['station']['point_nm']))),
    )
    checked = CheckedTopology(large, topology_certificate(large))
    receipt = checked.result
    if not receipt['topology_complete'] or (
        receipt['n_components'],
        receipt['n_boundary_patches'],
    ) != (3, 1):
        raise ArithmeticError(
            'The independent full topology disagrees with the two-void inventory'
        )
    network = build_network(large)
    results = []
    for radius in (SMALL, LARGE):
        (cut,) = [
            c for c in replay['cases']['covered_groove'] if F(c['probe_nm']) == radius
        ]
        row = _check_cut(
            replace(large, probe=radius),
            network,
            cut,
            positions,
            checked if radius == LARGE else None,
        )
        results.append(dict(probe_nm=str(radius), **row))
    return dict(
        schema='topomt.benchlab.roof-voids/1',
        protocol_sha256=PROTOCOL,
        replay_sha256=REPLAY,
        model_sha256=large.digest,
        atoms=len(large.atoms),
        transverse_margins_nm2=margins,
        certificate_sha256=receipt['certificate_sha256'],
        cuts=results,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
