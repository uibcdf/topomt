"""Track the free volumes of fixed east and north spans across probe radii."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_chamber_windows import _sleeve
from devtools.benchlab.multiarm_chamber import CASE, _config, reserve
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.benchlab.window_partition import _clip_points, _clipped
from devtools.reference_validator.model import Box, Model, decode_point, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.volume_request import VolumeRequest
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.data import DFNDData

PROTOCOL = '72351d22cbba1e402969d4694f846bde6fc43e72d5ebf3a0a1b3b260d5385b05'
STATIONS = '5867c147d60c08da60cacbd3992630c19ba13f158a095bcbe6be5f682fcdc56e'
RADII = (
    '3/32',
    '29/256',
    '127/1024',
    '65/512',
    '133/1024',
    '135/1024',
    '137/1024',
    '5/32',
)
CHECKED_RADII = ('29/256', '135/1024', '137/1024')
ARMS = {'east': 0, 'north': 1}
ACCESS = {
    'both': frozenset(('center', 'mouth')),
    'center_only': frozenset(('center',)),
    'mouth_only': frozenset(('mouth',)),
    'neither': frozenset(),
}
BUDGET = VolumeRequest(absolute_nm3=Fraction(1, 10**9))


def _verify_protocol() -> None:
    if sha256((CASE / 'span_history_protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The frozen span history protocol has changed')


def _supports(source: Model) -> dict:
    parent = _read(CASE / 'tight_predictions_v1.json.gz', STATIONS)
    hull = source.domain
    if not isinstance(hull, Box) or source.digest != parent['model_sha256']:
        raise ValueError('The fixed supports require the frozen tighter box geometry')
    spans = {}
    for arm, axis in ARMS.items():
        centers = [
            sum(map(Fraction, row), Fraction()) / 2
            for row in parent['intervals_nm'][arm]
        ]
        for i, (a, b) in enumerate(pairwise([*centers, hull.upper[axis]]), 1):
            spans[f'{arm}_{i}'] = (arm, (a, b), _sleeve(axis, a, b))
    return spans


def _classify(owner: int | str, center: int | str | None, mouths: set) -> str:
    if owner == center:
        return 'both' if owner in mouths else 'center_only'
    return 'mouth_only' if owner in mouths else 'neither'


def _summarize(pieces) -> dict[str, list[str]]:
    totals = {key: (Fraction(), Fraction()) for key in (*ACCESS, 'free')}
    for piece in pieces:
        lo, hi = map(Fraction, piece['volume_nm3'])
        for key in (piece['state'], 'free'):
            a, b = totals[key]
            totals[key] = (a + lo, b + hi)
    return {key: list(map(str, pair)) for key, pair in totals.items()}


def _first_sequence(cuts: list[tuple[Fraction, dict]]) -> dict | None:
    """Follow positive children of previously connected volume across the cuts."""
    previous_radius, previous = cuts[0]
    from_both = {k for k, row in previous.items() if row['state'] == 'both'}
    center_only: dict[str, list[str]] = {}
    first = None
    for radius, pieces in cuts[1:]:
        next_both = set()
        next_center_only = {}
        for key, child in pieces.items():
            parent = child['parent']
            before, after = previous[parent]['state'], child['state']
            if not ACCESS[after] <= ACCESS[before]:
                raise ArithmeticError(
                    'Fixed-target access violates monotone free-set inclusion'
                )
            if after == 'both' and parent in from_both:
                next_both.add(key)
            elif after == 'center_only':
                if parent in from_both and Fraction(child['volume_nm3'][0]) > 0:
                    next_center_only[key] = list(map(str, (previous_radius, radius)))
                elif parent in center_only:
                    next_center_only[key] = center_only[parent]
            elif (
                after == 'neither'
                and parent in center_only
                and Fraction(child['volume_nm3'][0]) > 0
                and first is None
            ):
                first = dict(
                    mouth_loss_nm=center_only[parent],
                    center_loss_nm=list(map(str, (previous_radius, radius))),
                    child_volume_nm3=child['volume_nm3'],
                )
        previous_radius, previous = radius, pieces
        from_both, center_only = next_both, next_center_only
    return first


def _native_owner(data: DFNDData, p: Point) -> int | None:
    loc = locate_anchor(data, puw.quantity(list(p), 'nm'), backend='python')
    if tuple(map(Fraction, loc['anchor_nm'])) != p:
        raise ArithmeticError('The DFN lookup must preserve the exact clipped witness')
    if loc['fit'] == 'free' and loc['component_id'] is None:
        raise ArithmeticError('A free witness has unresolved full-hull membership')
    return loc['component_id']


def _native_face_regions(cut: Model, patches: list[dict]) -> dict[str, set[int]]:
    box = cut.domain
    if not isinstance(box, Box):
        raise ValueError('The selected mouth is a declared hull face')
    centers = {a.source_id: a.center for a in cut.atoms}
    return {
        arm: {
            region_id
            for patch in patches
            if patch['on_hull']
            and all(centers[i][axis] == box.upper[axis] for i in patch['atom_indices'])
            for region_id in patch['region_ids']
        }
        for arm, axis in ARMS.items()
    }


def _span(
    cut: Model,
    box: Box,
    arm: str,
    data: DFNDData,
    center: int | None,
    mouths: set[int],
    previous: CheckedTopology | None,
) -> tuple[dict, CheckedTopology]:
    model = _clipped(cut, box)
    proof = topology_certificate(model)
    witnesses = {
        f'span-{i}': decode_point(proof['nodes'][group[0]])
        for i, group in enumerate(proof['components'])
    }
    receipt, checked = _measure_with_context(model, witnesses, BUDGET, proof=proof)
    parents = _clip_points(previous, witnesses) if previous is not None else {}
    volumes = {row['id']: row['volume_nm3'] for row in receipt['components']}
    pieces = {}
    for name, p in witnesses.items():
        region = receipt['locations'][name]['region']
        owner = _native_owner(data, p)
        if region not in volumes or region in pieces or owner is None:
            raise ArithmeticError(
                'Every clipped free piece needs a unique exact representative'
            )
        parent = parents[name]['region_id'] if parents else None
        if parents and parent is None:
            raise ArithmeticError(
                'A larger-probe piece is outside the preceding free set'
            )
        pieces[region] = dict(
            witness_nm=list(map(str, p)),
            state=_classify(owner, center, mouths),
            volume_nm3=volumes[region],
            hull_component=owner,
            parent=parent,
        )
    if set(pieces) != set(volumes):
        raise ArithmeticError('The clipped partition did not account for every volume')
    totals = _summarize(pieces.values())
    a, b = map(Fraction, totals['free'])
    c, d = map(Fraction, receipt['volume_nm3'])
    if max(a, c) > min(b, d):
        raise ArithmeticError(
            'Component volumes disagree with total clipped free volume'
        )
    return dict(
        arm=arm,
        pieces=pieces,
        totals_nm3=totals,
        model_sha256=model.digest,
        topology_sha256=receipt['topology_sha256'],
        volume_certificate_sha256=receipt['volume_certificate_sha256'],
    ), checked


def observe(radii: tuple[str, ...] = RADII) -> dict:
    """Measure full-hull access and bounded volumes on constant spatial supports."""
    _verify_protocol()
    base = reserve(tighter_north=True)
    return _observe_on(base, _supports(base), radii, PROTOCOL)


def _observe_on(
    base: Model, supports: dict, radii: tuple[str, ...], protocol: str
) -> dict:
    """Use the same clipped supports and lineage test on a registered control."""
    contexts: dict[str, CheckedTopology] = {}
    cuts = {}
    for radius in radii:
        cut = replace(base, probe=Fraction(radius))
        data = native_data(cut, backend='python')
        graph = data.dfn.region_graph
        if graph is None:
            raise ValueError('The span history requires a strict DFN')
        center = _native_owner(data, point((0, 0, 0)))
        # The native face read returns local regions. Reduce them to hull components.
        face_regions = _native_face_regions(cut, graph['patches'])
        mouths = {
            arm: {graph['nodes'][i]['component_id'] for i in regions}
            for arm, regions in face_regions.items()
        }
        rows = {}
        for key, (arm, _, box) in supports.items():
            row, checked = _span(
                cut, box, arm, data, center, mouths[arm], contexts.get(key)
            )
            rows[key] = row
            contexts[key] = checked
        cuts[radius] = dict(
            model_sha256=cut.digest,
            result_key=data.dfn.parameters['result_key'],
            center_component=center,
            mouth_components={k: sorted(v) for k, v in mouths.items()},
            openings_by_component=sorted(
                len(c['opening_ids']) for c in graph['components']
            ),
            spans=rows,
        )

    return dict(
        schema='topomt.benchlab.span-history/1',
        protocol_sha256=protocol,
        source_sha256=base.digest,
        radii_nm=list(radii),
        supports_nm={key: list(map(str, ab)) for key, (_, ab, _) in supports.items()},
        cuts=cuts,
        sequences={
            key: _first_sequence(
                [(Fraction(r), cuts[r]['spans'][key]['pieces']) for r in radii]
            )
            for key in supports
        },
    )


def _checked_mouths(cut: Model, patches: list[dict]) -> dict[str, set[str]]:
    planes = domain_planes(cut)
    return {
        arm: {
            patch['region_id']
            for patch in patches
            if any(
                planes[s['domain_plane_index']][axis] > 0
                for s in patch['face_supports']
            )
        }
        for arm, axis in ARMS.items()
    }


def evaluate(path: Path) -> dict:
    """Check full-hull attachments at the three registered reference radii."""
    _verify_protocol()
    base = reserve(tighter_north=True)
    raw = path.read_bytes()
    history = json.loads(gzip.decompress(raw))
    if (
        history['protocol_sha256'] != PROTOCOL
        or history['source_sha256'] != base.digest
        or history['radii_nm'] != list(RADII)
    ):
        raise ValueError('The reference requires the complete frozen sweep')
    result = {}
    for radius in CHECKED_RADII:
        cut = replace(base, probe=Fraction(radius))
        row = history['cuts'][radius]
        if cut.digest != row['model_sha256']:
            raise ValueError('The reference geometry or probe differs from DFND')
        checked = CheckedTopology(cut, topology_certificate(cut))
        receipt = checked.result
        owners = _checked_mouths(cut, receipt['boundary_patches'])
        anchors = {'center': point((0, 0, 0))}
        native = {}
        for key, span in row['spans'].items():
            for region, piece in span['pieces'].items():
                name = f'{key}:{region}'
                anchors[name] = point(list(map(Fraction, piece['witness_nm'])))
                native[name] = (span['arm'], piece['state'])
        query = _clip_points(checked, anchors)
        center = query['center']['region_id']
        states = {}
        for name, (arm, _) in native.items():
            owner = query[name]['region_id']
            states[name] = (
                _classify(owner, center, owners[arm]) if owner is not None else None
            )
        opening_counts = sorted(
            len(r['boundary_patch_ids']) for r in receipt['regions']
        )
        result[radius] = dict(
            witness_states=states,
            selected_faces_open={arm: bool(v) for arm, v in owners.items()},
            topology_sha256=receipt['certificate_sha256'],
            native_agrees=(
                states == {p: s for p, (_, s) in native.items()}
                and opening_counts == row['openings_by_component']
                and {k: bool(v) for k, v in owners.items()}
                == {k: bool(v) for k, v in row['mouth_components'].items()}
            ),
        )

    targets = _config()['window_locations_nm']
    sequences = {}
    for name, span in history['supports_nm'].items():
        arm = name.split('_')[0]
        sequences[name] = dict(
            reproduced=history['sequences'][name] is not None,
            inside_chamber=Fraction(span[1]) <= Fraction(targets[arm]),
        )
    return dict(
        schema='topomt.benchlab.span-history.reference/1',
        history_sha256=sha256(raw).hexdigest(),
        cuts=result,
        sequences=sequences,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--reference', type=Path)
    args = parser.parse_args()
    _write(args.output, evaluate(args.reference) if args.reference else observe())
