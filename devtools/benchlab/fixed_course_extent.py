"""Transfer fixed physical shape support between two open trench geometries."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

from devtools.benchlab import bent_trench_coverage as coverage
from devtools.benchlab import bent_trench_sections as sections
from devtools.benchlab import bent_trench_width as trench
from devtools.benchlab import local_wet_shape as shape
from devtools.benchlab.bent_trench_extent import remainder_groups
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.parent_shape_observations import (
    _bounds_for,
    _bundle,
    _roundtrip,
    _route_record,
)
from devtools.benchlab.partly_covered_groove import _box_margin
from devtools.benchlab.well_collar import _bounds
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd.core.probe_regions import sub
from topomt.dfnd.core.section_partition import face_polygon, opposite, solid_clip
from topomt.dfnd.feature_joint_partition import _section_plane

PROTOCOL = '4f434dc82d40bcbf815d17ed58be87dadff5af88deb0ece391010178c903c248'
H = trench.H
Point = tuple[F, F, F]
FRACTIONS = (F(1, 4), F(1, 2), F(3, 4))


def oblique_fixture() -> Model:
    """Build an oblique widening arm on the same full floor lattice."""
    sites = [
        point((x * H, y * H, z * H))
        for x, y, z in product(range(-9, 7), range(-2, 14), range(5))
        if z == 0
        or not (
            (-9 < x < 1 and abs(y) < 2)
            or (1 <= y < 13 and abs(4 * x - (y - 2)) < min(14, 6 + y))
        )
    ]
    atoms = tuple(Atom(i, p, H / 2) for i, p in enumerate(sites))
    return Model(atoms, H / 2, Box(sites[0], sites[-1]), PROTOCOL)


def physical_courses(case: str) -> tuple[dict[str, list[Point]], list[Point]]:
    """Give the two predeclared straight runs and a connecting route."""
    strips = trench._strip_paths()
    narrow, wide = strips['horizontal'], strips['vertical']
    if case == 'oblique':
        wide = [point((H * F(y - 2, 4), H * y, trench.HEIGHT)) for y in (6, 11)]
        turning = [point((-H, 0, trench.HEIGHT)), point((0, 2 * H, trench.HEIGHT))]
    elif case == 'right_angle':
        turning = [point((0, 0, trench.HEIGHT))]
    else:
        raise ValueError('Use a reserved trench geometry')
    return {'cleft': narrow, 'groove': wide}, [narrow[-1], *turning, wide[0]]


def _core(model, path, axis, cross_bounds):
    low, high = map(list, path)
    low[1 - axis], high[1 - axis] = cross_bounds
    low[2], high[2] = F(17, 16) * H, trench.TOP
    box = Box(point(low), point(high))
    clearance = _box_margin(model, box)
    if clearance <= 0:
        raise ArithmeticError('The independent reference box meets an expanded sphere')
    return dict(
        lower_nm=list(map(str, low)),
        upper_nm=list(map(str, high)),
        margin_nm2=str(clearance),
        volume_nm3=str((high[0] - low[0]) * (high[1] - low[1]) * (high[2] - low[2])),
    )


def _section_parts(arr, model, p, normal, eligible):
    """Carry the same whole free patch into each eligible finite sector."""
    geometry = arr.geometry
    atlas = geometry.atlas
    plane, scaled = _section_plane(atlas, p, normal)
    if not point_is_free(model, p):
        raise ArithmeticError('A reserved physical station is not free')
    whole = geometry.plane_support(plane)
    chosen = whole.locate_free(scaled)
    witnesses: dict[int, list[str]] = {}
    by_sector = {tuple(arr.parts[i]['sector']) for i in eligible}
    for signs in sorted(by_sector):
        facets, side = arr.sectors[signs]
        negative = solid_clip(facets, plane)
        if not negative or not solid_clip(facets, opposite(plane)):
            continue
        polygon = face_polygon(negative, plane)
        for witness in atlas.polygon(polygon).pieces:
            if whole.locate_free(witness) != chosen:
                continue
            q = point([F(x, atlas.scale) for x in witness])
            part = side.locate(witness) + arr.offsets[signs]
            if part not in eligible or not point_is_free(model, q):
                raise ArithmeticError(
                    'A planar witness has incompatible volume ownership'
                )
            witnesses.setdefault(part, list(map(str, q)))
    if arr.part(p, sections._signs(p, arr.cuts)) not in witnesses:
        raise ArithmeticError('The continued section lost the original station')
    return dict(
        station_nm=list(map(str, p)),
        part_witnesses_nm=witnesses,
        normal=list(map(str, normal)),
    )


def _fixed_support(arr, model, paths, sectors):
    assignments, evidence = {}, {}
    for axis, (label, (a, b)) in enumerate(paths.items()):
        eligible = {
            i for i, sector in sectors.items() if sector.split(',')[axis] == '1'
        }
        rows = [
            _section_parts(
                arr, model, sections._interpolate(a, b, f), point(sub(b, a)), eligible
            )
            for f in FRACTIONS
        ]
        assignments[label] = set.intersection(
            *(set(row['part_witnesses_nm']) for row in rows)
        )
        if not assignments[label]:
            raise ArithmeticError(
                'No connected part persists at all three fixed stations'
            )
        evidence[label] = rows
    return assignments, evidence


def _overlap(first, second):
    if max(first[0], second[0]) > min(first[1], second[1]):
        raise ArithmeticError('The same volume has disjoint bounds after refinement')


def _fine_owners(model, coarse, fine):
    coarse_indices = [fine.cuts.index(cut) for cut in coarse.cuts]
    by_owner = {i: [] for i in coarse.parts}
    atlas = coarse.geometry.atlas
    for j, row in fine.parts.items():
        signs = tuple(row['sector'][i] for i in coarse_indices)
        witness = sections._from_record(row['witness_nm'])
        if not point_is_free(model, witness):
            raise ArithmeticError('A refined part lacks its original free witness')
        # A refined connected part lies on one coarse side of each original
        # cut. Its free witness may lie on the closure of those sides.
        side = coarse.sectors[signs][1]
        owner = (
            side.locate(tuple(x * atlas.scale for x in witness)) + coarse.offsets[signs]
        )
        by_owner[owner].append(j)
    for i, children in by_owner.items():
        if (
            not children
            or sorted({o for j in children for o in fine.parts[j]['opening_ids']})
            != coarse.parts[i]['opening_ids']
        ):
            raise ArithmeticError(
                'Refinement changed a part or its original opening incidence'
            )
        _overlap(
            sections._interval_sum(children, fine.parts),
            sections._interval_sum([i], coarse.parts),
        )
    return by_owner


def _independent_sectors(model, arr, bounds, sectors):
    expected = coverage.measure(model, bounds, 128)
    native = {}
    for key, interval in expected['volume_nm3']['sectors'].items():
        ids = [i for i, sector in sectors.items() if sector == key]
        actual = sections._interval_sum(ids, arr.parts)
        lo, hi = map(F, interval)
        if not lo <= actual[0] <= actual[1] <= hi:
            raise ArithmeticError(
                'The partition disagrees with the independent lattice volume'
            )
        native[key] = coverage._pair(actual)
    openings = {sectors[i] for i, row in arr.parts.items() if row['opening_ids']}
    roof = expected['opening_nm2']['sectors']
    if (
        not {k for k, v in roof.items() if F(v[0]) > 0}
        <= openings
        <= {k for k, v in roof.items() if F(v[1]) > 0}
    ):
        raise ArithmeticError('The partition disagrees with independent roof incidence')
    return dict(volume_nm3=native, bounds=expected, opening_sectors=sorted(openings))


def _readback(
    topo, parent, opening, coarse, stations, profiles, paths, connector, volumes
):
    public = topo.get_feature_joint_partition(
        parent, [(puw.quantity(p, 'nm'), n) for p, n in stations], include_volumes=True
    )
    if (
        public['status'] not in ('separating', 'bypass')
        or public['planes'] != coarse.records
        or public['portals'] != coarse.portals
        or public['parts'] != coarse.parts
    ):
        raise ArithmeticError('The public partition does not reproduce the evidence')
    read_total = _bounds(topo.get_feature_center_volume(parent)['interval'], 'nm**3')
    _overlap(read_total, tuple(map(F, volumes['total_nm3'])))
    mouth = topo.get_feature_depth_profile(parent)['openings'][opening]['mouth_id']
    routes = {
        name: _route_record([list(map(str, p)) for p in path])
        for name, path in {**paths, 'connector': connector}.items()
    }
    observations = [
        dict(
            state='measured',
            shape=f'{name}_candidate',
            location=dict(kind='course_span', route=name),
            depth_nm=row['depth_nm'],
            width_nm=row['width_nm'],
            attributed_volume_nm3=list(volumes[f'{name}_only']),
        )
        for name, row in profiles.items()
    ]
    observations.append(
        dict(
            state='unresolved',
            shape=None,
            location=dict(kind='course_span', route='connector'),
            connector_part_of_unassigned_volume=True,
            unassigned_parent_volume_nm3=list(volumes['outside']),
        )
    )
    evidence = _bundle(
        topo,
        dict(parent=parent, mouth=mouth),
        opening,
        dict(
            summary='mixed',
            routes=routes,
            observations=observations,
            access=None,
            policy=dict(
                physical_station_fractions=list(map(str, FRACTIONS)),
                partition_key=public['partition_key'],
                attribution='exclusive_fixed_course_support',
                volume_nm3=volumes,
            ),
        ),
    )
    return _roundtrip('fixed_course_extent', topo, parent, evidence)


def study(case: str) -> dict:
    """Compare two arrangements and read back shape evidence on one parent."""
    protocol = trench.ROOT / 'devguide/DFND/fixed_course_extent_protocol.md'
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The reserved fixed-course protocol changed')
    model = oblique_fixture() if case == 'oblique' else trench.fixture()
    paths, connector = physical_courses(case)
    course = [*paths['cleft'], *connector[1:-1], *paths['groove']]
    if not all(segment_is_free(model, a, b) for a, b in pairwise(course)) or (
        segment_is_free(model, course[0], course[-1])
    ):
        raise ArithmeticError(
            'The all-atom course and chord controls did not reproduce'
        )
    profiles = {}
    for name, path in paths.items():
        spans = shape._measure_spans(model, path, model.probe)
        if any(s['shape'] != f'{name}_candidate' for s in spans):
            raise ArithmeticError(
                'The specified strip no longer has consistent local shape'
            )
        profiles[name] = dict(
            depth_nm=_bounds_for(spans, 'depth_nm'),
            width_nm=_bounds_for(spans, 'width_nm'),
            span_count=len(spans),
        )
    wide_cross = (
        (H / 2, 5 * H / 2) if case == 'oblique' else (-31 * H / 16, 31 * H / 16)
    )
    cores = dict(
        cleft=_core(model, paths['cleft'], 0, (-15 * H / 16, 15 * H / 16)),
        groove=_core(model, paths['groove'], 1, wide_cross),
    )
    bounds = tuple(
        tuple(p[axis] for p in path) for axis, path in enumerate(paths.values())
    )
    cuts = [
        (p, sections.NORMALS[axis])
        for axis, path in enumerate(paths.values())
        for p in path
    ]
    refined = cuts + [
        (sections._interpolate(a, b, f), sections.NORMALS[axis])
        for axis, ((a, b), f) in enumerate(
            zip(paths.values(), (F(7, 8), F(1, 8)), strict=True)
        )
    ]
    topo, raw = trench._capture(model, 'python')
    before, registry = _state(topo, raw), topo.to_records()
    (parent,) = [f.feature_id for f in topo.values() if f.feature_type == 'pocket']
    (opening,) = topo.get_feature_depth_profile(parent)['openings']
    coarse = sections.Arrangement(topo, cuts)
    fine = sections.Arrangement(topo, refined, geometry=coarse.geometry)
    sectors = {
        i: sections.coarse_sector(tuple(r['sector']), coarse.cuts, bounds)
        for i, r in coarse.parts.items()
    }
    reference = _independent_sectors(model, coarse, bounds, sectors)
    assigned, witnesses = _fixed_support(coarse, model, paths, sectors)
    owners = _fine_owners(model, coarse, fine)
    refined_assigned = {
        k: {j for i in ids for j in owners[i]} for k, ids in assigned.items()
    }
    if assigned['cleft'] & assigned['groove']:
        raise ArithmeticError('The two fixed courses claim some of the same volume')
    volumes, core_checks, remainder = {}, {}, {}
    for name, arr, attribution in (
        ('coarse', coarse, assigned),
        ('refined', fine, refined_assigned),
    ):
        outside = set(arr.parts) - attribution['cleft'] - attribution['groove']
        volume_sets = dict(
            cleft_only=attribution['cleft'],
            groove_only=attribution['groove'],
            outside=outside,
            total_nm3=set(arr.parts),
        )
        volumes[name] = {
            k: coverage._pair(sections._interval_sum(ids, arr.parts))
            for k, ids in volume_sets.items()
        }
        core_checks[name] = {
            k: sections._core(arr, record, attribution[k])
            for k, record in cores.items()
        }
        if any(row['fraction'] != '1' for row in core_checks[name].values()):
            raise ArithmeticError('Attribution has lost a clear reference box')
        groups = remainder_groups(
            arr.parts,
            attribution,
            [tuple(row['part_ids']) for row in arr.portals.values()],
        )
        anchors = {
            'turn': [
                sections._interpolate(a, b, F(1, 2)) for a, b in pairwise(connector)
            ],
            'narrow_end': [point((F(-31, 16), 0, trench.HEIGHT))],
            'wide_end': [
                point((F(39, 64), F(47, 16), trench.HEIGHT))
                if case == 'oblique'
                else point((0, F(35, 16), trench.HEIGHT))
            ],
        }
        located = {}
        for label, points in anchors.items():
            if not all(point_is_free(model, p) for p in points):
                raise ArithmeticError('A shape-independent anchor is excluded')
            ids = [arr.part(p, sections._signs(p, arr.cuts)) for p in points]
            owners_by_part = {
                p: i for i, row in enumerate(groups) for p in row['parts']
            }
            if not set(ids) <= outside:
                raise ArithmeticError('A turn or terminal witness was assigned a shape')
            located[label] = sorted({owners_by_part[i] for i in ids})
        remainder[name] = dict(groups=groups, witnesses=located)
    for k, interval in volumes['coarse'].items():
        _overlap(tuple(map(F, interval)), tuple(map(F, volumes['refined'][k])))
    public = _readback(
        topo,
        parent,
        opening,
        coarse,
        cuts,
        profiles,
        paths,
        connector,
        volumes['coarse'],
    )
    if before != _state(topo, raw) or registry != topo.to_records():
        raise ArithmeticError('The study changed the parent capture')
    return dict(
        schema='topomt.benchlab.fixed-course-extent/1',
        protocol_sha256=PROTOCOL,
        case=case,
        model_sha256=model.digest,
        atom_count=len(model.atoms),
        state=before,
        profiles=profiles,
        fixed_sections=witnesses,
        independent=reference,
        cores=cores,
        core_checks=core_checks,
        volumes=volumes,
        remainder=remainder,
        owners=owners,
        assignments={k: sorted(v) for k, v in assigned.items()},
        planes=dict(coarse=coarse.records, refined=fine.records),
        readback=public,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=('right_angle', 'oblique'))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study(args.case))
