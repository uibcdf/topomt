"""Audit which wet shapes have enough support for whole-feature admission."""

import argparse
from dataclasses import asdict, replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

from devtools.benchlab import slotted_trench, terminal_recess
from devtools.benchlab import slotted_trench_reference as ref
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.bent_trench_coverage import share
from devtools.benchlab.escape_cover import escape_cover
from devtools.benchlab.escape_maxima import interior_maxima
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.well_collar import _bounds, _overlap
from devtools.benchlab.wet_morphology_controls import development_shape
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.center_hull import hull_certificate
from devtools.reference_validator.hull_model import CenterSource
from devtools.reference_validator.model import Box, HullDomain, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw

PROTOCOL = 'aa115b2b469375446b00a5437fd2dd6f835ed5a34eec4dadc49fa62507bd37f3'
LINEAGE = {
    'lateral': '0fd1e9199d7fa83b4c1799687185fbec8f968c6b49583bd52d75b36bc10d5966',
    'paired': '3573131d9fc48e81b893fd84d5caaeaff35043f9cdcf5c5cc4d8dfa0b057a5ad',
}
Bounds = tuple[F, F]


def coverage_bounds(inside: Bounds, outside: Bounds, total: Bounds) -> dict:
    """Use conservation to bound the covered and unmeasured shares."""
    a = share(inside, total)
    b = share(outside, total)
    lo, hi = max(a[0], 1 - b[1]), min(a[1], 1 - b[0])
    if lo > hi:
        raise ArithmeticError('The slab and its complement do not cover the parent')
    return dict(
        inside_fraction=[str(lo), str(hi)],
        unmeasured_fraction=[str(1 - hi), str(1 - lo)],
        positive_unmeasured=outside[0] > 0,
    )


def _sum_volumes(parts: list[dict]) -> Bounds:
    return (
        sum((_bounds(row['volume_interval'], 'nm**3')[0] for row in parts), F(0)),
        sum((_bounds(row['volume_interval'], 'nm**3')[1] for row in parts), F(0)),
    )


def _slab(topo, fid, model, expected, old):
    z = ref.positions(model)['station'][2]
    half = F(expected['strip']['length_nm']) / 2
    stations = [(puw.quantity([x, F(0), z], 'nm'), (1, 0, 0)) for x in (-half, half)]
    partition = topo.get_feature_joint_partition(fid, stations, include_volumes=True)
    if partition['status'] != 'separating' or len(partition['planes']) != 2:
        raise ArithmeticError('The two ends do not define the expected slab')
    cuts = [F(p['offset_nm']) / p['normal'][0] for p in partition['planes']]
    limits = tuple(1 if x < 0 else -1 for x in cuts)
    parts = list(partition['parts'].values())
    inside = _sum_volumes([row for row in parts if tuple(row['sector']) == limits])
    outside = _sum_volumes([row for row in parts if tuple(row['sector']) != limits])
    total = tuple(map(F, old['volume_nm3']))
    if (
        sorted(cuts) != [-half, half]
        or not _overlap(_sum_volumes(parts), expected['full']['volume_nm3'])
        or {o for row in parts for o in row['opening_ids']}
        != set(map(int, old['openings']))
    ):
        raise ArithmeticError('Partition volume or original opening incidence changed')
    return dict(
        center_nm3=list(map(str, inside)),
        outside_nm3=list(map(str, outside)),
        **coverage_bounds(inside, outside, total),
    )


def _atom_roles(topo, fid):
    contact = topo.get_feature_atom_contacts(fid)
    names = ('support_atom_indices', 'wall_atom_indices', 'contactable_atom_indices')
    support, wall, reachable = (set(contact[n]) for n in names)
    context = topo.input_context
    if (
        context is None
        or not wall
        or not wall <= reachable
        or not (support | reachable) <= set(map(int, context.atom_indices))
        or support != set(topo[fid].atom_indices)
    ):
        raise ArithmeticError('The atom roles lost the captured source mapping')
    return {key: contact[key] for key in names}


def _readback(topo, fid, model, expected, roles):
    snapshot = _restore(topo)
    p = ref.positions(model)['station']
    access = snapshot.get_probe_access_profile(
        puw.quantity(list(p), 'nm'), backend='python'
    )
    (sample,) = access['samples']
    keys = ('fit', 'access', 'feature_id')
    if (
        {k: sample[k] for k in keys} != expected['station']
        or {str(i): o['mouth_id'] for i, o in sample['openings'].items()}
        != {i: row['mouth'] for i, row in expected['openings'].items()}
        or snapshot.get_feature_spatial_support(fid)
        != topo.get_feature_spatial_support(fid)
        or snapshot.to_records() != topo.to_records()
    ):
        raise ArithmeticError('The saved parent or one of its mouths changed')
    if roles is not None and _atom_roles(snapshot, fid) != roles:
        raise ArithmeticError('The saved atom roles changed ownership')
    support = asdict(snapshot.get_feature_spatial_support(fid))
    del support['context']['source_id']
    return support


def _closed_roof_witness(topo, model, maxima):
    probe = F(25, 64)
    radius = probe + model.atoms[0].radius
    if radius != F(33, 64):
        raise ValueError('Unexpected uniform sphere radius')
    xyz = {atom.center for atom in model.atoms}
    x, y, z = [sorted({p[i] for p in xyz}) for i in range(3)]
    faces = (
        set(product((x[0], x[-1]), y, z))
        | set(product(x, (y[0], y[-1]), z))
        | set(product(x, y, z[:1]))
    )
    dx, dy, dz = [max(b - a for a, b in pairwise(axis)) / 2 for axis in (x, y, z)]
    roof_gap = (y[-1] - y[0]) / 2
    if not (faces | set(product(x, (y[0], y[-1]), z[-1:]))) <= xyz or radius**2 <= max(
        dx**2 + dy**2, dx**2 + dz**2, dy**2 + dz**2, dx**2 + roof_gap**2
    ):
        raise ArithmeticError('The six original faces are not proved covered')
    for item in maxima['maxima']:
        p = point(list(map(F, item['position_nm'])))
        if F(item['squared_distance_nm2']) <= radius**2 or not segment_is_free(
            model, p, point((*p[:2], z[-1]))
        ):
            continue
        read = topo.get_probe_access_profile(
            puw.quantity(list(p), 'nm'),
            probe_radii=puw.quantity([model.probe, probe], 'nm'),
            backend='python',
        )
        before, after = read['samples']
        if before['access'] != 'open' or (
            after['fit'],
            after['access'],
            after['feature_type'],
        ) != ('free', 'enclosed', 'void'):
            raise ArithmeticError(
                'The public profile disagrees with the independently closed hull'
            )
        return dict(
            position_nm=item['position_nm'],
            probe_nm=str(probe),
            roof_covered=True,
            before=before['feature_type'],
            after=after['feature_type'],
        )
    return dict(status='no_matching_witness')


def study(case: str) -> dict:
    """Compare the original shape and escape evidence with an exact public slab."""
    if case not in (*ref.LEVELS, 'slot_closed'):
        raise ValueError('Use one of the reserved slotted trench controls')
    i = {'slot': 1, 'slot_closed': 2}.get(case, 0)
    source_case = 'slot' if case == 'slot_closed' else case
    model = ref.fixture(source_case, ref.PROBES[i])
    expected, old = ref.read(source_case)[i], slotted_trench.read(source_case)[i]
    topo, raw = terminal_recess._capture(model, 'python')
    registry = topo.to_records()
    fid = old['station']['feature_id']
    parent = topo[fid]
    state = _state(topo, raw)
    if (
        state != old['state']
        or {f.feature_id: f.feature_type for f in topo.values()} != old['families']
    ):
        raise ArithmeticError('The strict wet, dry or public baseline changed')
    dlo, dhi = map(F, expected['strip']['depth_nm'])
    wlo, whi = map(F, expected['strip']['width_nm'])
    depth, width = (dlo, dhi), (wlo, whi)
    shape = development_shape(
        depth, width, F(expected['strip']['length_nm']) > width[1]
    )
    observation: dict
    if case == 'slot':
        outline = {a.source_id: a.center[2] for a in model.atoms}
        graph = topo.dfnd.dfn.region_graph
        heights = {
            outline[i]
            for o in graph['openings']
            for j in o['patch_ids']
            for i in graph['patches'][j]['atom_indices']
        }
        if (
            not isinstance(model.domain, Box)
            or len(old['openings']) != 6
            or heights != {model.domain.upper[2]}
        ):
            raise ArithmeticError(
                'The slot must have six apertures on the same original roof'
            )
        observation = dict(
            disposition='six_openings_on_one_facet', slab=None, clearance_cover=None
        )
        roles = None
    elif case == 'slot_closed':
        if old['openings'] or parent.feature_type != 'void':
            raise ArithmeticError(
                'The exact slot reference is enclosed at the final probe'
            )
        observation = dict(
            disposition='no_openings_enclosed', slab=None, clearance_cover=None
        )
        roles = None
    else:
        source = CenterSource.from_model(model)
        hull = HullDomain(source.to_record(), hull_certificate(source))
        if set(hull.vertices) != set(model.domain.vertices):
            raise ArithmeticError('The independent hull differs from the captured box')
        cover = escape_cover(replace(model, domain=hull), levels=12, budget=30_000)
        extrema = interior_maxima(
            model, expected['proof'], expected['full']['topology_sha256']
        )
        if cover['status'] == 'no_trapping' and extrema['maxima']:
            raise ArithmeticError('The independent clearance proofs disagree')
        slab = _slab(topo, fid, model, expected, old)
        observation = dict(
            disposition='unresolved_local_shape'
            if shape == 'unresolved'
            else 'local_shape_only',
            slab=slab,
            clearance_cover={
                k: v for k, v in cover.items() if k != 'scientific_attribution'
            },
            clearance_extrema=extrema,
        )
        if case in ('deep', 'boundary'):
            observation['closed_roof_witness'] = _closed_roof_witness(
                topo, model, extrema
            )
        roles = _atom_roles(topo, fid)
    support = _readback(topo, fid, model, old, roles)
    if _state(topo, raw) != state or topo.to_records() != registry:
        raise ArithmeticError('The study changed the original feature registry')
    return dict(
        case=case,
        probe_nm=str(model.probe),
        reference_sha256=ref.DIGESTS[source_case],
        archive_sha256=slotted_trench.DIGESTS[source_case],
        state=state,
        parent=fid,
        parent_type=parent.feature_type,
        support=support,
        source_atom_roles=roles,
        opening_ids=list(map(int, old['openings'])),
        independent_strip=expected['strip'],
        local_shape=shape,
        **observation,
    )


def recess_controls() -> dict:
    """Project the reserved recess lineage evidence to admission dispositions."""
    case_root = terminal_recess.lateral.CASE
    lateral, paired = (
        _read(case_root / f'{name}_radius_lineage_v1.json.gz', LINEAGE[name])
        for name in ('lateral', 'paired')
    )
    return {
        name: dict(
            receipt_sha256=LINEAGE[name],
            original_openings=row['levels'][0]['geometry']['opening_ids'],
            enclosed_descendants=sorted(
                d['feature_id'] for d in row['levels'][-1]['geometry'].values()
            ),
            disposition=role,
        )
        for name, row, role in (
            ('lateral', lateral, 'one_verified_recess_and_a_local_approach'),
            ('paired', paired, 'two_equivalent_recesses_with_one_common_approach'),
        )
    }


def main() -> None:
    """Execute one declared case and write a new evidence file."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=(*ref.LEVELS, 'slot_closed', 'recesses'))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new destination')
    path = ref.ROOT / 'devguide/DFND/static_morphology_closeout_protocol.md'
    if sha256(path.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The declared closeout protocol changed')
    result = recess_controls() if args.case == 'recesses' else study(args.case)
    _write(
        args.output,
        dict(
            result,
            protocol_sha256=PROTOCOL,
            schema='topomt.benchlab.static-morphology/1',
        ),
    )


if __name__ == '__main__':
    main()
