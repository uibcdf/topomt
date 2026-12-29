"""Verify complete finite topology and opening assignments on the two lattice cuts."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from itertools import islice, product
from pathlib import Path

from devtools.benchlab import shape_escape_reference as ref
from devtools.benchlab import shape_escape_replay as replay
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.shape_study import locate
from devtools.benchlab.well_collar import build_network
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from topomt.dfnd import DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result


def reduce_model(source: Model, radius: F) -> Model:
    """Discard only covered slabs and provably redundant balls for verification."""
    ref._banks(source)
    # Eighths of the lattice pitch. In each removed slab the nearest
    # complete lattice sheet is <= margin away in the normal direction.
    margin = 13 if radius >= F(0.39) else 4
    unit = ref.P / 8
    expanded2 = ((ref.R + radius) / unit) ** 2
    if radius < 0 or expanded2 <= margin**2 + 2 * 4**2:
        raise ValueError('The probe radius cannot seal the discarded slabs')
    lo = (-48 + margin, -16 + margin, 8 + margin)
    hi = (48 - margin, 16 - margin, 40)
    domain = Box(point([v * unit for v in lo]), point([v * unit for v in hi]))
    sites = {tuple(x / unit for x in a.center): a for a in source.atoms}
    if len(sites) != len(source.atoms) or any(t % 8 for s in sites for t in s):
        raise ValueError('Expected one atom per occupied lattice site')
    if any(
        (8 * i, 8 * j, 8 * k) not in sites
        for i, j, k in product(range(-7, 8), range(-4, 5), range(6))
        if abs(i) == 6 or k == 1
    ):
        raise ValueError('Missing an inner sheet needed to cover a discarded slab')

    def keep(s):
        # An adjacent atom of the same radius on the box side of a
        # bisector covers everything its more distant neighbor covers.
        if (
            sum(
                max(0, lower - v, v - upper) ** 2
                for v, lower, upper in zip(s, lo, hi, strict=True)
            )
            > expanded2
        ):
            return False
        for i, v in enumerate(s):
            for step in (-8, 8):
                if (step == 8 and v + 4 <= lo[i]) or (step == -8 and v - 4 >= hi[i]):
                    if s[:i] + (v + step,) + s[i + 1 :] in sites:
                        return False
        return True

    return replace(
        source,
        domain=domain,
        probe=radius,
        atoms=tuple(a for s, a in sites.items() if keep(s)),
    )


def _openings(network, radius, cut):
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=float(radius),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        min_size=0,
        backend='python',
        workers=1,
    )
    topo = _topography_from_dfnd_result(None, network, raw)
    state = _state(topo, raw)
    if any(state[key] != value for key, value in cut['graph'].items()):
        raise ArithmeticError('The full capture changed before opening comparison')
    data = getattr(topo, 'dfnd')
    graph = data.dfn.region_graph
    ids = {
        getattr(f, 'component_key'): f.feature_id
        for f in topo.values()
        if f.feature_type != 'mouth'
    }
    bindings = {}
    for component in graph['components']:
        fid = ids[component['component_key']]
        openings = topo.get_feature_depth_profile(fid)['openings']
        bindings[component['id']] = (fid, openings)
    for i in range(-4, 4):
        xyz = point(((i + F(1, 2)) * ref.P, 0, ref.H))
        position = locate(data, xyz)
        fid, mouths = bindings[position['component_id']]
        mouth = mouths[_opening(graph, position)]['mouth_id']
        if mouth is None:
            raise ArithmeticError('Missing public mouth')
        yield f'exit-{i}', xyz, fid, mouth


def _assign(checked, observed):
    # A single physical opening can have multiple witnesses. A witness
    # belongs to exactly one original opening and its incident parent.
    by_region: dict[str, dict] = {}
    items = iter(observed)
    while batch := list(islice(items, 32)):
        points = {key: p for key, p, _, _ in batch}
        locations = checked.query_anchors(anchors=points, pairs=[])['locations']
        for key, _, fid, mouth in batch:
            hit = locations[key]
            region, patch = hit['region_id'], hit['boundary_patch_id']
            if (region is None) != (fid is None) or (patch is None) != (mouth is None):
                raise ArithmeticError(f'Different fit or boundary contact at {key}')
            if region is None:
                continue
            row = by_region.setdefault(region, dict(feature_id=fid, mouths={}))
            if row['feature_id'] != fid or (
                patch and row['mouths'].setdefault(patch, mouth) != mouth
            ):
                raise ArithmeticError(f'Contradictory membership at {key}')
    return by_region


def _check_cut(source, network, anchors, cut):
    radius = F(cut['probe_nm'])
    reduced = reduce_model(source, radius)
    checked = CheckedTopology(reduced, topology_certificate(reduced))
    receipt = checked.result
    if not receipt['topology_complete']:
        raise ArithmeticError('Incomplete topology')
    rows = [
        (
            name,
            point(list(map(F, anchors[name]['point_nm']))),
            entry['feature_id'],
            None,
        )
        for name, entry in cut['points'].items()
    ]
    rows.extend(
        (fid, point(list(map(F, void['center_nm']))), fid, None)
        for fid, void in cut['voids'].items()
    )
    if radius < ref.TEST:
        rows.extend(_openings(network, radius, cut))
    assigned = _assign(checked, rows)
    parents = {v['feature_id'] for v in assigned.values()}
    mouths = {m for v in assigned.values() for m in v['mouths'].values()}
    families = cut['families']
    if (
        len(parents) != receipt['n_components']
        or len(parents) != sum(families.values()) - families.get('mouth', 0)
        or len(mouths) != receipt['n_boundary_patches']
        or len(mouths) != families.get('mouth', 0)
        or any(
            set(assigned[r['region_id']]['mouths']) != set(r['boundary_patch_ids'])
            for r in receipt['regions']
        )
    ):
        raise ArithmeticError('The complete component or opening assignment differs')
    return dict(
        probe_nm=str(radius),
        validator_atoms=len(reduced.atoms),
        reduced_model_sha256=reduced.digest,
        certificate_sha256=receipt['certificate_sha256'],
        regions=len(parents),
        openings=len(mouths),
        assignment=assigned,
        witnesses=len(rows),
    )


def check_case(case: str, *, radii: tuple[F, ...] = replay.RADII) -> dict:
    """Match sample ownership to the full region and opening partition."""
    source = ref.controls.fixture(case)[0]
    network = build_network(source)
    prior = _read(ref.ROOT / f'shape_escape_{case}_v1.json.gz', replay.REPLAYS[case])
    original = _read(ref.ROOT / 'shape_escape_reference_v1.json.gz', replay.REFERENCE)[
        'cases'
    ][case]
    if (
        source.digest != prior['model_sha256']
        or source.digest != original['model_sha256']
    ):
        raise ValueError('The source changed')
    cuts = []
    for radius in radii:
        (cut,) = [r for r in prior['cuts'] if F(r['probe_nm']) == radius]
        checked = _check_cut(source, network, original['anchors'], cut)
        cuts.append(checked)
        print(
            case,
            float(radius),
            checked['validator_atoms'],
            checked['regions'],
            checked['openings'],
            flush=True,
        )
    return dict(
        schema='topomt.benchlab.shape-escape-topology/1',
        case=case,
        source_atoms=len(source.atoms),
        replay_sha256=replay.REPLAYS[case],
        cuts=cuts,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--case', choices=tuple(replay.REPLAYS), required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, check_case(args.case))
