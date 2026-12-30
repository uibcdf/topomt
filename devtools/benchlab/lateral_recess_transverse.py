"""Transfer transverse support to the independent lateral-recess control."""

import argparse
from dataclasses import asdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import bent_trench_coverage as coverage
from devtools.benchlab import bent_trench_sections as sections
from devtools.benchlab import bent_trench_transverse_support as support
from devtools.benchlab import lateral_reference as lateral
from devtools.benchlab import slotted_trench
from devtools.benchlab import terminal_recess as terminal
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.partly_covered_groove import _box_margin
from devtools.benchlab.trench_recess import PITCH as H
from devtools.benchlab.trench_recess import PROBES, fixture
from devtools.benchlab.well_collar import _bounds, _overlap
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.topography.spatial_support import SpatialSupport

ROOT = Path(__file__).resolve().parents[2]
PROTOCOL = '65218072cc2255a5c2bbf407bb1b43f61241fbc5946b91ba7e27d2520a96de18'
NECK = F(1, 2)
RADII = {int(128 * r): r for r in PROBES[:3]}
Point = tuple[F, F, F]


def course_prism() -> Box:
    """Return the declared clear prism along the exposed trench."""
    return Box(
        point((-2 * H, -F(3, 4) * H, -F(15, 16) * H)),
        point((2 * H, F(3, 4) * H, 0)),
    )


def prism_margin(model: Model) -> F:
    """Check the entire clear prism against all expanded source atoms."""
    return _box_margin(model, course_prism())


def _close_intervals(values: dict, prior: dict) -> None:
    if set(values) != set(prior):
        raise ArithmeticError('The measured wall lost source atoms')
    for atom, interval in values.items():
        if not _overlap(coverage._parse_bounds(interval), prior[atom]):
            raise ArithmeticError(f'Changed wall area at source atom {atom}')


def _registered(
    topo, saved: dict, independent: dict, model: Model, points: dict
) -> dict:
    positions = terminal._locations(
        topo,
        independent['full'],
        saved['parents'],
        saved['state']['result_key'],
        saved['mouth'],
        model.probe,
        'python',
        points,
    )
    roots = {}
    bounds = {r['id']: r['volume_nm3'] for r in independent['full']['components']}
    for reference_id, prior in saved['parents'].items():
        fid = prior['feature_id']
        volume = _bounds(topo.get_feature_center_volume(fid)['interval'], 'nm**3')
        walls = terminal._wall_areas(topo.get_feature_wall_areas(fid)['atoms'])
        _close_intervals(walls, prior['walls_nm2'])
        roots[reference_id] = dict(
            feature_id=fid,
            volume_nm3=coverage._checked(volume, bounds[reference_id]),
            wall_atom_area_nm2=walls,
        )
    parents = {item.feature_id: item.feature_type for item in topo.values()}
    if parents != saved['families']:
        raise ArithmeticError('The public family inventory changed')
    bindings = {}
    for fid in parents:
        binding = topo.get_feature_spatial_support(fid)
        if not isinstance(binding, SpatialSupport):
            raise ArithmeticError('The registered feature has lost its spatial support')
        expected = (
            'probe_center_opening' if fid == saved['mouth'] else 'probe_center_region'
        )
        if (
            binding.kind != expected
            or binding.context.result_key != saved['state']['result_key']
        ):
            raise ArithmeticError('Support changed feature, opening or probe context')
        bindings[fid] = asdict(binding)
    return dict(positions=positions, families=parents, roots=roots, bindings=bindings)


def _near_neck(
    topo, model: Model, saved: dict, independent: dict, points: dict
) -> dict:
    name = 'neck'
    label = independent['full']['locations']['middle']['region']
    front = saved['parents'][label]
    out = terminal._measure_section(
        topo,
        model,
        name,
        independent['slices'][name],
        front,
        saved['state']['result_key'],
        'python',
        lateral,
        (0, 1, 0),
        points,
    )
    previous = saved['slices'][name]
    if out['status'] != previous['status']:
        raise ArithmeticError('The restored capture changed availability of the neck')
    if 'parts' not in out:
        if out != previous:
            raise ArithmeticError('The closed neck changed its public readback')
        return out
    coverage._checked(coverage._parse_bounds(out['area_nm2']), previous['area_nm2'])
    for side, part in out['parts'].items():
        expected = previous['parts'][side]
        coverage._checked(
            coverage._parse_bounds(part['volume_nm3']), expected['volume_nm3']
        )
        _close_intervals(part['walls_nm2'], expected['walls_nm2'])
        if part['opening_ids'] != expected['opening_ids']:
            raise ArithmeticError('The cut changed a physical mouth')
    a, b = (set(out['parts'][side]['walls_nm2']) for side in ('course', 'recess'))
    out['shared_wall_atom_ids'] = sorted(map(int, a & b))
    return out


def _parts(
    arr: sections.Arrangement, independent: dict, saved: dict
) -> set[int] | None:
    all_parts = set(arr.parts)
    whole = sections._interval_sum(all_parts, arr.parts)
    coverage._checked(whole, independent['full']['volume_nm3'])
    openings = {oid for p in arr.parts.values() for oid in p['opening_ids']}
    if openings != {saved['opening']}:
        raise ArithmeticError('The arrangement lost the original mouth')
    if (1, NECK) not in arr.cuts:
        return None
    axis_index = arr.cuts.index((1, NECK))
    distal = {i for i, p in arr.parts.items() if p['sector'][axis_index] > 0}
    coverage._checked(
        sections._interval_sum(distal, arr.parts),
        independent['slices']['neck']['distal']['volume_nm3'],
    )
    if any(arr.parts[i]['opening_ids'] for i in distal):
        raise ArithmeticError('A distal part unexpectedly touches the original opening')
    return distal


def _partition(
    topo,
    model: Model,
    course: list[Point],
    points: dict,
    saved: dict,
    independent: dict,
    *,
    include_neck: bool,
) -> dict:
    x, y = sections.NORMALS
    stations = [(course[0], x), (course[-1], x)]
    if include_neck:
        stations.append((points['neck'], y))
    arr = sections.Arrangement(topo, stations)
    distal = _parts(arr, independent, saved)
    chain = arr.track(course)
    if chain['status'] != 'measured':
        raise ArithmeticError('The independently clear straight course was not located')
    starts = set(chain['parts'])
    edges = [tuple(p['part_ids']) for p in arr.portals.values()]
    recess = arr.part(points['recess'], sections._signs(points['recess'], arr.cuts))
    prism = course_prism()
    length = [b - a for a, b in zip(prism.lower, prism.upper, strict=True)]
    ref = dict(
        lower_nm=list(map(str, prism.lower)),
        upper_nm=list(map(str, prism.upper)),
        volume_nm3=str(length[0] * length[1] * length[2]),
    )
    samples = {}
    total = sections._interval_sum(arr.parts, arr.parts)
    lo, hi = course[0][0], course[-1][0]
    for name, fractions in support.SAMPLES.items():
        rows = [
            support.slice_parts(
                arr, model, 0, sections.station(course, 0, lo + f * (hi - lo))
            )
            for f in fractions
        ]
        supports = [set(row['parts']) for row in rows]
        rule_results = {}
        for rule in ('any', 'every'):
            selected = support.reached(
                starts,
                starts | support.select_parts(supports, every=rule == 'every'),
                edges,
            )
            volume = sections._interval_sum(selected, arr.parts)
            result = dict(
                measured_parts=sorted(selected),
                measured_nm3=coverage._pair(volume),
                course_prism=sections._core(arr, ref, selected),
                includes_recess_witness=recess in selected,
            )
            if distal is not None:
                groups = dict(
                    course_only=selected - distal,
                    recess_only=distal - selected,
                    overlap=selected & distal,
                    outside=set(arr.parts) - selected - distal,
                )
                result['regions'] = {
                    k: coverage._pair(sections._interval_sum(v, arr.parts))
                    for k, v in groups.items()
                }
                result['shares'] = {
                    k: coverage._pair(
                        coverage.share(sections._interval_sum(v, arr.parts), total)
                    )
                    for k, v in groups.items()
                }
            rule_results[rule] = result
        samples[name] = dict(
            fractions=list(map(str, fractions)), sections=rows, rules=rule_results
        )
    return dict(
        planes=arr.records,
        samples=samples,
        chain=chain,
        recess_part=recess,
        distal_parts=sorted(distal) if distal is not None else None,
    )


def study(probe: F) -> dict:
    """Compare the two open arrangements and read back the contact closure."""
    if (
        sha256(
            (ROOT / 'devguide/DFND/lateral_recess_transverse_protocol.md').read_bytes()
        ).hexdigest()
        != PROTOCOL
        or probe not in RADII.values()
    ):
        raise ValueError('The reserved transverse comparison changed')
    model = fixture('lateral', probe)
    saved = terminal.receipt(probe, case='lateral')
    independent = lateral.read(probe)
    points = lateral.positions()
    course = [points[k] for k in ('west', 'middle', 'east')]
    margin = prism_margin(model)
    if margin <= 0 or not all(
        segment_is_free(model, a, b) for a, b in zip(course, course[1:])
    ):
        raise ArithmeticError('The independent course and prism must remain clear')
    topo, raw = terminal._capture(model, 'python')
    before = _state(topo, raw)
    registry = topo.to_records()
    if before != saved['state']:
        raise ArithmeticError(
            'The native capture differs from the archived paired result'
        )
    live = _registered(topo, saved, independent, model, points)
    restored = _restore(topo)
    readback = _registered(restored, saved, independent, model, points)
    if (
        readback != live
        or restored.to_records() != registry
        or _state(restored, raw) != before
    ):
        raise ArithmeticError('The saved registry, support or original graph changed')
    neck = _near_neck(restored, model, saved, independent, points)
    routes = terminal._query_routes(
        restored,
        model,
        saved['positions']['middle']['feature_id'],
        saved['opening'],
        before['result_key'],
        points,
        'lateral',
    )
    if routes != saved['routes']:
        raise ArithmeticError('The restored route reports differ from the archive')
    if restored.to_records() != registry or _state(restored, raw) != before:
        raise ArithmeticError('The readback changed the registry or graph')
    layouts = {}
    if probe < H / 2:
        layouts = {
            name: _partition(
                topo, model, course, points, saved, independent, include_neck=flag
            )
            for name, flag in (('course_planes', False), ('with_neck', True))
        }
    if topo.to_records() != registry or _state(topo, raw) != before:
        raise ArithmeticError('The experiment changed the open parent')
    # Source occurrence IDs were already compared across the snapshot; the
    # receipt keeps the deterministic geometry, result and support keys.
    for binding in readback['bindings'].values():
        del binding['context']['source_id']
    return dict(
        schema='topomt.benchlab.lateral-recess-transverse/1',
        protocol_sha256=PROTOCOL,
        reference_sha256=lateral.DIGESTS[probe],
        archive_sha256=terminal.LATERAL_DIGESTS[probe],
        probe_nm=str(probe),
        state=before,
        course_prism_margin_nm2=str(margin),
        profile=slotted_trench._measure(model, course),
        public_readback=readback,
        neck=neck,
        routes=routes,
        layouts=layouts,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe_ticks_in_128_per_nm', type=int, choices=tuple(RADII))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study(RADII[args.probe_ticks_in_128_per_nm]))
