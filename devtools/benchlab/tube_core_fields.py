"""Separate probe-radius capacity cores from fixed-probe depth plateaus."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab import two_chamber_tube as tube
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _capture, _state
from devtools.benchlab.probe_access_volumes import _sum, native_data
from devtools.benchlab.probe_radius_tree import (
    _opening_id,
    five_node_control,
    probe_radius_tree,
)
from devtools.benchlab.regional_volumes import regional_volumes
from devtools.benchlab.y_cut_study import _volume
from devtools.reference_validator.model import Atom, Box, Model, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _exact, _outward, _sqrt
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import point_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd._component_graph import bottom_up

CASES = ('original', 'buried')
INPUT = '49502af95f9f8fc2bfe53ace208fb7fb4b8b1bee5f2a0e4dc1a941df170efe82'
PLAN = '5e96040d57a01ac0745677724479cc4c0f1a962d8502c194b155b2478b94c699'
INVENTORY = ((0, 0), (2, 0), (2, 0), (2, 2), (2, 2), (1, 2))
OBSERVATIONS = 'c9679f1bdb5f5b5545bc4b22afd486825339a86506e265ccca580173e39b29b6'


def _read_input() -> dict:
    raw = (tube.CASE / 'core_field_input_v1.json').read_bytes()
    if (
        sha256(raw).hexdigest() != INPUT
        or sha256((tube.CASE / 'core_fields_protocol.md').read_bytes()).hexdigest()
        != PLAN
    ):
        raise ValueError('Changed tube core study input or protocol')
    spec = json.loads(raw)
    if spec['base_input_sha256'] != tube.INPUT_DIGEST:
        raise ValueError('Changed original atomic input')
    return spec


def _buried(spec, original):
    """Check exact containment of each added atom and its center."""
    if not isinstance(original.domain, Box):
        raise ValueError('Expected the original rectangular hull')
    parents = {a.source_id: a for a in original.atoms}
    added = []
    for i, x, y, z, radius, owner in spec['buried_sites']:
        atom = Atom(i, point((x, y, z)), F(radius))
        parent = parents[owner]
        gap = parent.radius - atom.radius
        distance2 = sum(
            (a - b) ** 2 for a, b in zip(atom.center, parent.center, strict=True)
        )
        if (
            gap <= 0
            or distance2 >= gap**2
            or not all(
                lo < v < hi
                for lo, v, hi in zip(
                    original.domain.lower,
                    atom.center,
                    original.domain.upper,
                    strict=True,
                )
            )
        ):
            raise ValueError('An added ball may change physical support')
        added.append(atom)
    return tuple(added)


def fixture(probe_nm: float, case: Literal['original', 'buried']) -> Model:
    """Return one representation of the same exact probe-center geometry."""
    spec = _read_input()
    model = tube.reference_model(probe_nm)
    if case == 'original':
        return model
    if case != 'buried':
        raise ValueError('Unknown tube mesh')
    return replace(
        model,
        atoms=model.atoms + _buried(spec, model),
        source_sha256=record_digest([tube.INPUT_DIGEST, INPUT]),
    )


def analytic_reference() -> dict:
    """Enclose the actual peaks and path limits without using a tessellation."""
    spec = _read_input()
    model = tube.reference_model(spec['fixed_depth_probe_nm'])
    half, side, end_radius, middle_radius = F(1, 2), F(3, 8), F(1, 4), F(5, 16)
    # The plane-to-axis maximum argument uses four equal-radius
    # corner balls on each ring and the original rectangular hull.
    expected = {
        (x, y, z, middle_radius if x == 0 else end_radius)
        for x in (-half, F(0), half)
        for y in (-side, side)
        for z in (-side, side)
    }
    if {(*a.center, a.radius) for a in model.atoms} != expected:
        raise ValueError('The clearance formula requires three symmetric rings')
    radial2 = 2 * side**2
    delta = middle_radius - end_radius

    def compare(x):
        left, right = x**2 + radial2, (half - x) ** 2 + radial2
        gap = left - right - delta**2
        return F(-1) if gap <= 0 else gap**2 - 4 * delta**2 * right

    lo, hi = F(0), half
    if not compare(lo) < 0 < compare(hi):
        raise ArithmeticError('Expected an interior peak in each half')
    for _ in range(56):
        mid = (lo + hi) / 2
        sign = compare(mid)
        if sign == 0:
            lo = hi = mid
            break
        if sign < 0:
            lo = mid
        else:
            hi = mid
    p = (_sqrt(lo**2 + radial2, 96) - _exact(middle_radius)).lower
    q = (_sqrt(hi**2 + radial2, 96) - _exact(middle_radius)).upper
    peak = str((lo + hi) / 2)

    def clearance(radius):
        bounds = _sqrt(radial2, 96) - _exact(radius)
        return [str(bounds.lower), str(bounds.upper)]

    added = _buried(spec, model)
    return dict(
        peak_abs_x_nm=[str(lo), str(hi)],
        peak_clearance_nm=[str(p), str(q)],
        peaks_nm={'left': [str(-F(peak)), '0', '0'], 'right': [peak, '0', '0']},
        terminal_clearance_nm=clearance(end_radius),
        throat_clearance_nm=clearance(middle_radius),
        buried_containment={
            atom.source_id: row[-1]
            for atom, row in zip(added, spec['buried_sites'], strict=True)
        },
    )


def five_node(reverse: bool) -> dict:
    """Use identical five-site support for the two trees."""
    probe = five_node_control(reverse=reverse)
    ordered = [name for name, _ in probe['positions']]
    graph = {
        i: {j for j in (i - 1, i + 1) if 0 <= j < len(ordered)}
        for i in range(len(ordered))
    }
    tree = bottom_up(graph, {0, len(ordered) - 1})
    first = next(level for level in probe['levels'] if level['regions'])
    return dict(
        capacity_peaks=sorted(
            p for group in first['regions'] for p in group['members']
        ),
        depth_peaks=sorted(
            ordered[i]
            for level in tree['levels']
            for group in level['groups']
            if group['event'] == 'birth'
            for i in group['region_ids']
        ),
        depths={ordered[i]: d for i, d in tree['depths'].items()},
        interior_join=next(
            [row['larger_probe_angstrom'], row['smaller_probe_angstrom']]
            for row in probe['intervals']
            if row['regions']['joins']
        ),
    )


def physical() -> dict:
    """Verify the inventory against the independent validator and analytic brackets."""
    spec = _read_input()
    result = analytic_reference()
    for field, passing, failing in (
        ('peak_clearance_nm', 0.308, 0.309),
        ('terminal_clearance_nm', 0.278, 0.285),
        ('throat_clearance_nm', 0.215, 0.22),
    ):
        low, high = map(F, result[field])
        if not F(passing) < low <= high < F(failing):
            raise ValueError('A physical event is outside its registered samples')
    peaks = {name: point(list(map(F, xyz))) for name, xyz in result['peaks_nm'].items()}
    ends = {name: point(xyz) for name, xyz in tube.read_input()['mouth_points'].items()}
    rows = []
    for radius in spec['probe_radii_nm']:
        model = tube.reference_model(radius)
        checked = CheckedTopology(model, topology_certificate(model))
        pairs = (
            [('left', 'right')]
            if all(point_is_free(model, p) for p in peaks.values())
            else []
        )
        query = checked.query_anchors(anchors=peaks | ends, pairs=pairs)
        locations = query['locations']
        rows.append(
            dict(
                probe_radius_nm=radius,
                model_sha256=model.digest,
                certificate_sha256=query['topology_certificate_sha256'],
                n_regions=checked.result['n_components'],
                n_openings=checked.result['n_boundary_patches'],
                anchor_regions={k: locations[k]['region_id'] for k in peaks},
                mouth_openings={k: locations[k]['boundary_patch_id'] for k in ends},
                interior_path=query['pairs'][0]['connected'] if pairs else None,
            )
        )
    if tuple((row['n_regions'], row['n_openings']) for row in rows) != INVENTORY:
        raise ValueError(
            'Independent tube inventory differs from the analytic prediction'
        )
    return dict(result, profiles=rows)


def _depth(data):
    graph = data.dfn.region_graph
    cells = {c['tetrahedron_id']: c['atom_indices'] for c in graph['cells']}
    profiles = {}
    for component in graph['components']:
        cid = component['id']
        tree = data.analyze_component(cid).bottom_up()
        if tree['status'] != 'resolved':
            profiles[cid] = dict(depth_status=tree['status'], depths=None)
            continue
        maximum = max(tree['depths'].values())
        plateaus = [
            dict(
                depth=level['depth'],
                regions=group['region_ids'],
                witness_nm=[
                    graph['nodes'][i]['witness_nm'] for i in group['region_ids']
                ],
                atom_supports=[
                    cells[graph['nodes'][i]['tetrahedron_id']]
                    for i in group['region_ids']
                ],
            )
            for level in tree['levels']
            for group in level['groups']
            if group['event'] == 'birth'
        ]
        profiles[cid] = dict(
            depth_status='resolved',
            depths=tree['depths'],
            deepest=maximum,
            birth_plateaus=plateaus,
        )
    return profiles


def predict(case: Literal['original', 'buried'], backend: Literal['python', 'rust']):
    """Freeze a sampled tree and two depth fields before locating analytic landmarks."""
    spec = _read_input()
    radius = spec['fixed_depth_probe_nm']
    model = fixture(radius, case)
    data = native_data(model, backend=backend)
    tree = probe_radius_tree(
        data, puw.quantity(spec['probe_radii_nm'], 'nm'), backend=backend
    )
    # Scientific attribution accompanies the original result. Mesh comparisons
    # below use physical support and geometry fields.
    for level in tree['levels']:
        level.pop('scientific_attribution', None)
    return dict(
        model=model.digest,
        cells=len(data.dfn.region_graph['cells']),
        tree=tree,
        fixed_depth=_depth(data),
        enclosed_depth=_depth(
            data.at_probe(puw.quantity(0.285, 'nm'), backend=backend)
        ),
    )


def score(
    case: Literal['original', 'buried'],
    backend: Literal['python', 'rust'],
    prediction,
    reference,
):
    """Compare branches and depth supports only after freezing their predictions."""
    spec = _read_input()
    model = fixture(spec['fixed_depth_probe_nm'], case)
    if prediction['model'] != model.digest:
        raise ValueError('The prediction belongs to another input')
    data = native_data(model, backend=backend)
    tree = prediction['tree']
    series = tree['levels']
    if (
        tuple((len(row['regions']), len(row['openings'])) for row in series)
        != INVENTORY
    ):
        raise ValueError('Review the strict inventory against the independent geometry')
    if not all(
        row['regions']['complete'] and row['openings']['complete']
        for row in tree['intervals']
    ):
        raise ValueError('Unresolved lineage at a sampled tube cut')
    points = reference['peaks_nm'] | {'throat': ['0', '0', '0']}
    ends = tube.read_input()['mouth_points']
    rows = []
    for expected, level in zip(reference['profiles'], series, strict=True):
        r = level['probe_radius_nm']
        state = data.at_probe(puw.quantity(r, 'nm'), backend=backend)
        openings = {
            k: _opening_id(locate_anchor(state, puw.quantity(q, 'nm'), backend=backend))
            for k, q in ends.items()
        }
        locations = {
            k: locate_anchor(
                state, puw.quantity(list(map(F, q)), 'nm'), backend=backend
            )
            for k, q in points.items()
        }
        if expected['probe_radius_nm'] != r or any(
            (openings[k] is None) != (v is None)
            for k, v in expected['mouth_openings'].items()
        ):
            raise ValueError('Review native terminal openings against the reference')
        left, right, throat = (locations[name] for name in ('left', 'right', 'throat'))
        if expected['interior_path'] is None:
            valid = left['access'] == right['access'] == 'excluded'
        else:
            joined = expected['interior_path']
            valid = (
                None not in (left['component_id'], right['component_id'])
                and (left['component_id'] == right['component_id']) == joined
                and throat['access'] == ('open' if joined else 'excluded')
            )
            for side, anchor in (('left', left), ('right', right)):
                observed = {o['id'] for o in anchor['openings'] or ()}
                expected_ids = (
                    set(openings.values())
                    if joined
                    else set()
                    if openings[f'{side}_end'] is None
                    else {openings[f'{side}_end']}
                )
                valid &= observed == expected_ids
        if not valid:
            raise ValueError(
                'Review peak membership and access against the axial reference'
            )
        rows.append(
            dict(
                radius_nm=r,
                anchors={
                    k: {f: v[f] for f in ('access', 'component_id', 'region_ids')}
                    for k, v in locations.items()
                },
            )
        )

    (parent,) = prediction['fixed_depth'].values()
    depths = {int(k): v for k, v in parent['depths'].items()}
    highest = {i for i, depth in depths.items() if depth == parent['deepest']}
    total, volumes = regional_volumes(model, data.dfn.region_graph)
    for item in rows[-1]['anchors'].values():
        incident = set(item['region_ids'])
        item['depth_hops'] = sorted({depths[i] for i in incident})
        item['deepest_incidence'] = sorted(incident & highest)
    if any(
        row['depth_status'] != 'enclosed'
        for row in prediction['enclosed_depth'].values()
    ):
        raise ValueError('Depth to an opening is undefined in enclosed components')
    plateau = _outward(_exact(1000) * _sum(volumes[i] for i in highest), 80)
    return dict(
        samples=rows,
        deepest_volume_A3=_volume(plateau),
        total_volume_A3=_volume(_outward(_exact(1000) * total, 80)),
    )


def _read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def _observations():
    raw = (tube.CASE / 'core_fields_observations_v1.json.gz').read_bytes()
    if sha256(raw).hexdigest() != OBSERVATIONS:
        raise ValueError('Changed core field observations')
    return json.loads(gzip.decompress(raw))


def public_depth(
    case: Literal['original', 'buried'], backend: Literal['python', 'rust']
):
    """Read the depth motif from Topography and verify the registered mesh control."""
    frozen = _observations()['cases'][case]
    (expected,) = frozen['prediction']['fixed_depth'].values()
    radius = _read_input()['fixed_depth_probe_nm']
    model = fixture(radius, case)
    topo, _, (channel,), _ = _capture(model, backend)
    report = topo.get_feature_depth_motifs(
        channel.feature_id, depth_cut_hops=expected['deepest']
    )
    depths = {str(i): row['depth_hops'] for i, row in report['regions'].items()}
    plateaus = [(c['depth_hops'], c['plateau_region_ids']) for c in report['cores']]
    recorded = [(p['depth'], p['regions']) for p in expected['birth_plateaus']]
    throat = locate_anchor(topo.dfnd, puw.quantity([0, 0, 0], 'nm'), backend=backend)
    if (
        model.digest != frozen['prediction']['model']
        or depths != expected['depths']
        or plateaus != recorded
        or len(report['openings']) != 2
        or report['saddles']
        or not set(throat['region_ids']) <= set(plateaus[0][1])
    ):
        raise ArithmeticError('Public depth motifs differ from the checked tube')
    sealed, _, voids, _ = _capture(fixture(0.285, case), backend)
    enclosure = [
        sealed.get_feature_depth_motifs(void.feature_id, depth_cut_hops=0)
        for void in voids
    ]
    if len(enclosure) != 2 or any(
        row['status'] != 'enclosed' or row['cut'] is not None for row in enclosure
    ):
        raise ArithmeticError('The enclosed lobes cannot have mouth-depth motifs')
    return dict(
        schema='topomt.benchlab.public-depth-motifs/1',
        mesh=case,
        observations_sha256=OBSERVATIONS,
        result_key=report['result_key'],
        mesh_key=report['mesh_key'],
        probe_radius_nm=radius,
        cores=report['cores'],
        cut=report['cut'],
        openings=report['openings'],
        throat_region_ids=throat['region_ids'],
        enclosed_feature_ids=[row['feature_id'] for row in enclosure],
    )


def public_capacity(
    case: Literal['original', 'buried'], backend: Literal['python', 'rust']
):
    """Verify capacity bounds, finite route support and original parent scope."""
    spec = _read_input()
    radius = spec['fixed_depth_probe_nm']
    model = fixture(radius, case)
    topo, original, (channel,), _ = _capture(model, backend)
    before, features = _state(topo, original), topo.to_records()
    report = topo.get_feature_capacity_motifs(
        channel.feature_id, puw.quantity(spec['probe_radii_nm'], 'nm'), backend=backend
    )
    observations = _observations()
    frozen = observations['cases'][case]['prediction']
    reference = observations['reference']
    levels = report['levels']
    if (
        model.digest != frozen['model']
        or report['status'] != 'resolved'
        or _state(topo, original) != before
        or topo.to_records() != features
        or tuple((len(r['regions']), len(r['openings'])) for r in levels) != INVENTORY
        or len(report['cores']) != 2
    ):
        raise ArithmeticError('Public capacity scope differs from the checked tube')
    for low, high in zip(levels, frozen['tree']['levels'], strict=True):
        if any(
            low[k] != high[k] for k in ('probe_radius_nm', 'result_key', 'openings')
        ):
            raise ArithmeticError('Public radius cut differs from the frozen reference')
        if [
            {k: v for k, v in r.items() if k != 'core_ids'} for r in low['regions']
        ] != high['regions']:
            raise ArithmeticError('Public capacity cut differs in finite wet support')
    births, escapes, joins = [], [], []
    for interval in report['intervals']:
        bracket = (interval['smaller_probe_nm'], interval['larger_probe_nm'])
        for key, name, table in (
            ('first_seen_ids', 'peak_clearance_nm', births),
            ('escapes', 'terminal_clearance_nm', escapes),
            ('join_witnesses', 'throat_clearance_nm', joins),
        ):
            found = (
                interval['regions'][key] if key == 'first_seen_ids' else interval[key]
            )
            if found:
                lo, hi = map(F, reference[name])
                if not F(bracket[0]) < lo <= hi <= F(bracket[1]):
                    raise ArithmeticError(f'Public interval does not enclose {name}')
                table.append(dict(radius_interval_nm=bracket, events=found))
    if (len(births), len(escapes), len(joins)) != (1, 1, 1):
        raise ArithmeticError('Expected one sampled interval for each event family')
    if [len(row[0]['events']) for row in (births, escapes, joins)] != [2, 2, 1]:
        raise ArithmeticError('The public event inventory differs from the reference')
    return dict(
        schema='topomt.benchlab.public-capacity-motifs/1',
        mesh=case,
        observations_sha256=OBSERVATIONS,
        result_key=report['result_key'],
        mesh_key=report['mesh_key'],
        cores=report['cores'],
        levels=[
            {k: v for k, v in row.items() if k != 'source_attribution'}
            for row in levels
        ],
        births=births,
        escapes=escapes,
        joins=joins,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        'stage',
        choices=('reference', 'prediction', 'score', 'public-depth', 'public-capacity'),
    )
    parser.add_argument('scratch', type=Path)
    parser.add_argument('--case', choices=CASES, default='original')
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    prefix = f'{args.case}.{args.backend}'
    ref_path = args.scratch / 'core_fields.reference.json.gz'
    pred_path = args.scratch / f'{prefix}.prediction.json.gz'
    if args.stage == 'reference':
        _write(ref_path, physical())
    elif args.stage == 'prediction':
        _write(pred_path, predict(args.case, args.backend))
    elif args.stage == 'public-depth':
        _write(
            args.scratch / f'{prefix}.public_depth.json.gz',
            public_depth(args.case, args.backend),
        )
    elif args.stage == 'public-capacity':
        _write(
            args.scratch / f'{prefix}.public_capacity.json.gz',
            public_capacity(args.case, args.backend),
        )
    else:
        _write(
            args.scratch / f'{prefix}.score.json.gz',
            score(
                args.case,
                args.backend,
                _read(pred_path),
                _read(ref_path),
            ),
        )
