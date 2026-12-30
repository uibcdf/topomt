"""Track cut-defined trench recesses across strict probe-radius captures."""

import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import lateral_reference as lateral
from devtools.benchlab import paired_recess, terminal_recess, terminal_reference
from devtools.benchlab import paired_recess_reference as paired
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.boundary_alternatives import compare
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.trench_recess import PROBES, fixture
from devtools.benchlab.well_collar import _bounds, _overlap
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify.geometry import _squared, point_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._radius_lineage import _interval, _radius_cut
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.section_partition import SectionAtlas
from topomt.dfnd.data import DFNDData
from topomt.dfnd.feature_depth import _parent
from topomt.dfnd.feature_joint_partition import _section_plane
from topomt.topography.Topography import Topography

Point = tuple[F, F, F]
PROTOCOL = '3fcfd6aacef7232af53ea16b14776624210c51be4b008495f69f749035c1b78c'
ROOT = Path(__file__).resolve().parents[2]
RADII = PROBES[:3]
LATERAL_NECKS = (
    '89b8b0a2969e638ba65246b1286605f256dca788d16f897ca01d3c9588fd23e8',
    'ea472b96ee4dfc6151c0282fcb8a83e6188c1669676b0368a81f22405e0b6ae9',
    '9ff3f7e206a08544089fdb6da9ba65f59f063bc30774f04216847a73950e2d78',
)


@dataclass(frozen=True)
class RecessCut:
    """A planar patch and the outward side of the bounded recess."""

    station: Point
    axis: int
    sign: int

    @property
    def normal(self) -> Point:
        return point([self.sign if self.axis == i else 0 for i in range(3)])

    def beyond(self, p: Point) -> bool:
        return self.sign * (p[self.axis] - self.station[self.axis]) > 0


def select_witnesses(margins: dict[Point, F], *, limit: int = 5) -> list[Point]:
    """Select well-cleared sites, favoring separation after the first site."""
    maximum = max(margins.values(), default=F(0))
    remaining = {p for p, m in margins.items() if m > 0 and 2 * m >= maximum}
    selected: list[Point] = []
    while remaining and len(selected) < limit:
        p = min(
            remaining,
            key=lambda p: (
                -min((_squared(p, q) for q in selected), default=F(0)),
                -margins[p],
                p,
            ),
        )
        selected.append(p)
        remaining.remove(p)
    return selected


def _stored_point(values) -> Point:
    return point(list(map(F, values)))


def _lateral_artifact(index: int) -> dict:
    ticks = int(128 * RADII[index])
    return _read(
        lateral.CASE / f'lateral_{ticks}_inferred_neck_v1.json.gz', LATERAL_NECKS[index]
    )


def _cut_inputs(case: str) -> dict[str, RecessCut]:
    if case == 'lateral':
        frames = [_lateral_artifact(i)['evidence'] for i in (0, 1)]
        plane = frames[0]['section']
        if any(f['section'] != plane or not f['same_reference_plane'] for f in frames):
            raise ValueError('The two reserved lateral sections must coincide')
        (p,) = plane['stations_nm']
        if plane['normal'] != [0, 1, 0]:
            raise ValueError('The frozen lateral cut has a different normal')
        return {'recess': RecessCut(_stored_point(p), 1, 1)}
    stations = paired_recess.receipt(RADII[0])['positions']
    return {
        f'{side}_recess': RecessCut(
            _stored_point(stations[f'{side}_neck']['xyz_nm']), 0, sign
        )
        for side, sign in zip(paired.SIDES, (-1, 1), strict=True)
    }


def _margin(model: Model, p: Point) -> F:
    return min(
        _squared(p, a.center) - (a.radius + model.probe) ** 2 for a in model.atoms
    )


def _witnesses(topo, model, parent, cuts):
    graph = topo.dfnd.dfn.region_graph
    nodes = graph['nodes']
    xyz = {_stored_point(nodes[i]['witness_nm']) for i in parent['region_ids']}
    distinct = {
        p: _margin(model, p) for p in xyz if any(c.beyond(p) for c in cuts.values())
    }
    groups = {
        name: select_witnesses({p: m for p, m in distinct.items() if cut.beyond(p)})
        for name, cut in cuts.items()
    }
    if any(not members for members in groups.values()):
        raise ArithmeticError(
            'An inferred piece has no eligible witness in the base graph'
        )
    return groups


def _capture(model, template, archive):
    if template is None:
        topo, raw = terminal_recess._capture(model, 'python')
    else:
        dfnd = template.dfnd
        raw = dfnd.network.get_topography(
            query=dfnd.dfn.query.replace(probe_radius=float(model.probe)),
            min_size=0,
            backend='python',
            workers=1,
        )
        topo = _topography_from_dfnd_result(None, dfnd.network, raw)
        _check_model(topo.dfnd, model)
        if topo.dfnd.network is not dfnd.network:
            raise ArithmeticError('A comparison must use the same atom-defined mesh')
    state = _state(topo, raw)
    if state != archive['state']:
        raise ArithmeticError(
            'The wet or dry capture differs from the paired reference'
        )
    if {item.feature_id: item.feature_type for item in topo.values()} != archive[
        'families'
    ]:
        raise ArithmeticError('The public families differ from the expected capture')
    return topo, raw, state


def _sample(row):
    keys = (
        'fit',
        'access',
        'component_id',
        'component_key',
        'feature_id',
        'feature_type',
        'result_key',
    )
    return {k: row[k] for k in keys} | {
        'opening_ids': None if row['openings'] is None else sorted(row['openings'])
    }


def _looks(topo: Topography, model: Model, anchors: dict[str, Point]) -> dict:
    result = {}
    for label, p in anchors.items():
        report = topo.get_probe_access_profile(
            puw.quantity(list(p), 'nm'), backend='python'
        )
        (single,) = report['samples']
        if _stored_point(report['position_nm']) != p or (
            single['fit'] == 'free'
        ) != point_is_free(model, p):
            raise ArithmeticError(
                'The public witness disagrees with the all-atom fit predicate'
            )
        result[label] = _sample(single)
    return result


def _open_partition(topo, parent, model, cuts, anchor_sets, anchors, ref, opening):
    report = compare(
        topo,
        parent,
        model,
        {'necks': [(c.station, c.normal) for c in cuts.values()]},
        anchors,
        measure=True,
        check_reference=False,
    )
    trial = report['candidates']['necks']
    if trial['status'] != 'separating' or len(trial['pieces']) != len(cuts) + 1:
        raise ArithmeticError(
            'The measured cuts must exhaust the wet parent in connected pieces'
        )
    overlay = report['overlay']
    rooms, used = {}, set()
    for name, cut in cuts.items():
        (i,) = [
            i
            for i, row in enumerate(overlay['planes'])
            if (
                row['normal'][cut.axis] > 0
                and F(row['offset_nm']) / row['normal'][cut.axis]
                == cut.station[cut.axis]
            )
        ]
        expected = {
            k for k, row in overlay['parts'].items() if row['sector'][i] == cut.sign
        }
        (j,) = [
            j
            for j, row in enumerate(trial['pieces'])
            if set(row['part_ids']) == expected
        ]
        room = trial['pieces'][j]
        free = [
            k
            for k in anchor_sets[name]
            if report['anchor_original'][k]['fit'] == 'free'
        ]
        if (
            room['opening_ids']
            or not room['boundary_portal_ids']
            or not free
            or any(trial['anchors'][k] != j for k in free)
        ):
            raise ArithmeticError(
                'The entire distal halfspace must stay in the same mouthless cut piece'
            )
        if used.intersection(expected):
            raise ArithmeticError('The two delimited interiors overlap')
        used.update(expected)
        if not _overlap(
            tuple(map(F, room['volume'])), ref['slices']['neck']['distal']['volume_nm3']
        ):
            raise ArithmeticError(
                'The clipped part disagrees with the independent volume'
            )
        rooms[name] = dict(
            volume_nm3=room['volume'], part_ids=room['part_ids'], opening_ids=[]
        )
    course = trial['pieces'][trial['anchors']['course']]
    full_volume = ref['full']['volume_nm3']
    volume = [sum(F(row['volume'][i]) for row in trial['pieces']) for i in (0, 1)]
    if (
        set(course['part_ids']) != overlay['parts'].keys() - used
        or course['opening_ids'] != [opening]
        or not _overlap(tuple(volume), full_volume)
    ):
        raise ArithmeticError(
            'The common course must retain the mouth and conserve the parent volume'
        )
    return dict(
        rooms=rooms,
        course_volume_nm3=course['volume'],
        opening_ids=course['opening_ids'],
    )


def _contact(case, topo, model, cuts, last, anchor_sets, held, ref, opening):
    data = topo.dfnd
    geometry = SectionAtlas(data.network, data.dfn.query.probe_radius)
    expected_area = (
        lateral.area(model.probe, 'neck')
        if case == 'lateral'
        else terminal_reference.area(model.probe, 'neck')
    )
    if case == 'paired':
        paired.reflection(model)
    if expected_area.upper != 0 or last['course']['opening_ids'] != [opening]:
        raise ArithmeticError(
            'The independent neck or exterior opening changed at contact'
        )
    owners, containment = set(), {}
    by_ref = {row['id']: row['volume_nm3'] for row in ref['full']['components']}
    known = _looks(topo, model, {k: held[k] for k in cuts})
    for name, cut in cuts.items():
        plane, _ = _section_plane(geometry.atlas, cut.station, cut.normal)
        if geometry.plane_support(plane).pieces or _margin(model, cut.station) != 0:
            raise ArithmeticError('The full separator must close at strict contact')
        surviving = [k for k in anchor_sets[name] if last[k]['fit'] == 'free']
        owner = known[name]
        fid = owner['feature_id']
        if (
            not surviving
            or fid in owners
            or owner['feature_type'] != 'void'
            or owner['access'] != 'enclosed'
            or owner['opening_ids'] != []
            or not cut.beyond(held[name])
            or any(last[k] != owner for k in surviving)
        ):
            raise ArithmeticError(
                'The traced interior did not reach its distinct enclosed recess'
            )
        owners.add(fid)
        volume = _bounds(topo.get_feature_center_volume(fid)['interval'], 'nm**3')
        if not _overlap(volume, by_ref[ref['full']['locations'][name]['region']]):
            raise ArithmeticError(
                'The enclosed volume differs from the independent reference'
            )
        containment[name] = dict(
            feature_id=fid,
            component_id=owner['component_id'],
            volume_nm3=list(map(str, volume)),
            surviving=surviving,
            held_out_nm=list(map(str, held[name])),
            free_planar_patches=0,
            fit_at_neck='contact',
            opening_ids=[],
        )
    return containment


def _public_sweep(topo, label, anchors, levels):
    report = topo.get_probe_access_profile(
        puw.quantity(list(anchors[label]), 'nm'),
        probe_radii=puw.quantity(list(RADII), 'nm'),
        backend='python',
    )
    samples = [_sample(row) for row in report['samples']]
    if (
        samples != [row['witnesses'][label] for row in levels]
        or report['escape']['status'] != 'bracketed'
    ):
        raise ArithmeticError(
            'The multi-radius reader disagrees with the captured profiles'
        )
    return dict(
        witness=label,
        status='bracketed',
        largest_open_nm=str(
            F(puw.get_value(report['escape']['largest_open'], to_unit='nm'))
        ),
        smallest_enclosed_nm=str(
            F(puw.get_value(report['escape']['smallest_enclosed'], to_unit='nm'))
        ),
    )


def study(case: str) -> dict:
    """Prove containment of the tracked recesses and record their public readback."""
    if case not in ('lateral', 'paired'):
        raise ValueError('Use a reserved trench case')
    cuts = _cut_inputs(case)
    reference, archive = (
        (lateral, lambda r: terminal_recess.receipt(r, case='lateral'))
        if case == 'lateral'
        else (paired, paired_recess.receipt)
    )
    held = reference.positions()
    previous_capture: tuple[DFNDData, dict] | None = None
    levels: list[dict] = []
    intervals: list[dict] = []
    base = None
    anchors: dict[str, Point] = {'course': held['middle']}
    anchor_sets: dict[str, list[str]] = {}
    for i, radius in enumerate(RADII):
        model = fixture(case, radius)
        past, ref = archive(radius), reference.read(radius)
        topo, raw, state = _capture(model, base, past)
        registry = topo.to_records()
        front = topo[past['positions']['middle']['feature_id']]
        if base is None:
            base = topo
            _, parent = _parent(topo.dfnd, front)
            for name, points in _witnesses(topo, model, parent, cuts).items():
                group = {f'{name}_{j}': p for j, p in enumerate(points)}
                anchors.update(group)
                anchor_sets[name] = list(group)
        witnesses = _looks(topo, model, anchors)
        if i < 2:
            geometry = _open_partition(
                topo, front, model, cuts, anchor_sets, anchors, ref, past['opening']
            )
            if any(
                w['fit'] == 'free' and w['feature_id'] != front.feature_id
                for w in witnesses.values()
            ):
                raise ArithmeticError(
                    'At an open probe every surviving witness belongs to the common pocket'
                )
        else:
            geometry = _contact(
                case,
                topo,
                model,
                cuts,
                witnesses,
                anchor_sets,
                held,
                ref,
                past['opening'],
            )
        data = topo.dfnd
        native = _radius_cut(data)
        if previous_capture is not None:
            previous_data, previous_native = previous_capture
            events = _interval(native, previous_native, previous_data, 'python')
            intervals.append(
                {k: events[k] for k in ('regions', 'openings', 'intermediate_topology')}
            )
        previous_capture = data, native
        levels.append(
            dict(
                probe_nm=str(radius),
                state=state,
                witnesses=witnesses,
                geometry=geometry,
            )
        )
        if registry != topo.to_records() or state != _state(topo, raw):
            raise ArithmeticError('The lineage study changed the original capture')
    if base is None:
        raise ArithmeticError('Missing base capture')
    if any(
        not row['regions']['complete'] or not row['openings']['complete']
        for row in intervals
    ):
        raise ArithmeticError('The native component or opening inclusion is unresolved')
    contact = levels[-1]['geometry']
    higher_ids = sorted(
        [
            levels[-1]['witnesses']['course']['component_id'],
            *(row['component_id'] for row in contact.values()),
        ]
    )
    smaller_id = levels[-2]['witnesses']['course']['component_id']
    if intervals[-1]['regions']['joins'] != [
        dict(smaller_id=smaller_id, larger_ids=higher_ids)
    ]:
        raise ArithmeticError(
            'The enclosed interiors must descend from the same original wet parent'
        )
    public = _public_sweep(
        base, next(iter(contact.values()))['surviving'][0], anchors, levels
    )
    other = None
    if case == 'lateral':
        residual = _lateral_artifact(2)['evidence']['residual_cut']
        (station,) = residual['section']['stations_nm']
        owner = _looks(topo, model, {'station': _stored_point(station)})['station']
        if (
            owner['feature_id'] != front.feature_id
            or owner['feature_id'] == contact['recess']['feature_id']
        ):
            raise ArithmeticError('The residual cut must belong to the open course')
        other = dict(
            owner=owner['feature_id'],
            station_nm=station,
            volume_nm3=residual['distal_volume_nm3'],
        )
    return dict(
        schema='topomt.benchlab.recess-radius-lineage/1',
        protocol_sha256=PROTOCOL,
        case=case,
        source_reference_sha256={str(r): reference.DIGESTS[r] for r in RADII},
        cuts={
            name: dict(
                station_nm=list(map(str, c.station)), normal=list(map(str, c.normal))
            )
            for name, c in cuts.items()
        },
        anchors_nm={k: list(map(str, p)) for k, p in anchors.items()},
        anchor_sets=anchor_sets,
        levels=levels,
        native_intervals=intervals,
        public_sweep=public,
        residual_cut=other,
    )


def main() -> None:
    """Replay one reserved case and write a new receipt."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=('lateral', 'paired'))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    if (
        sha256(
            (ROOT / 'devguide/DFND/recess_radius_lineage_protocol.md').read_bytes()
        ).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The reserved lineage protocol changed')
    _write(args.output, study(args.case))


if __name__ == '__main__':
    main()
