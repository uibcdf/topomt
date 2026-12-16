"""Bind the prism profiles to independent references and two transfer controls."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from importlib.metadata import version
from itertools import product
from pathlib import Path
from typing import Literal

from devtools.benchlab import route_enclosure
from devtools.benchlab import square_window_native as native
from devtools.benchlab import square_window_reference as square
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import native_result
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify._interval import _exact, _Interval
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.dfnd.api import _topography_from_dfnd_result

PROTOCOL = (
    Path(__file__).resolve().parents[2] / 'devguide/DFND/route_enclosure_protocol.md'
)
DIGEST = '39ba267082d46d80d6cb6051a873583fd8864e24ff14606bb62250919ef3c9b9'
CONTROLS = ('two_gaps', 'obstructed_rays')


def control(name: str) -> Model:
    """Build a held-out variant from the frozen site list and protocol."""
    if name not in CONTROLS or sha256(PROTOCOL.read_bytes()).hexdigest() != DIGEST:
        raise ValueError('Unknown control or changed protocol')
    full = square.model('extension_7')
    layers = (0, 3, 4, 8) if name == 'two_gaps' else (0, 8)
    atoms = tuple(a for a in full.atoms if a.source_id // 4 in layers)
    box = Box(atoms[0].center, atoms[-1].center)
    if name == 'obstructed_rays':
        offsets = ((-0.0875, 0), (0.0875, 0), (0, -0.0875), (0, 0.0875))
        atoms += tuple(
            Atom(i, point([x, y, 0.75]), F(0.01))
            for i, (x, y) in enumerate(offsets, 36)
        )
    digest = sha256(f'{square.INPUT}/{DIGEST}/{name}'.encode()).hexdigest()
    return Model(
        atoms, full.probe, box, digest, interpretation='received_binary64_nm'
    ).with_center_hull()


def control_reference(name: str) -> dict:
    """Certify the hull and independently check the additional escape routes."""
    source = control(name)
    a = F(0.175)
    ends = {'entry': point([0, 0, 0]), 'exit': point([0, 0, 1.5])}
    if name == 'two_gaps':
        ends['first'] = point([a, 0, F(9, 32)])
        ends['second'] = point([a, 0, F(9, 8)])
        return _measure(source, ends)
    z = F(3, 4)
    normals = [point([x, y, z]) for x, y in ((a, 0), (-a, 0), (0, a), (0, -a))]
    corners = [point([x, y, z]) for x, y in product((-a, a), repeat=2)]
    target = point([0, 0, z])
    ends.update({f'corner{i}': p for i, p in enumerate(corners)})
    result = _measure(source, ends)
    result['normal_clear'] = [segment_is_free(source, target, p) for p in normals]
    result['diagonal_clear'] = [segment_is_free(source, target, p) for p in corners]
    return result


LENGTH = F(3, 2)
TOLERANCE = F('1e-11')  # nm


def expected(variant: str) -> dict:
    """Obtain the independent length and opening targets, in nm."""
    rows = native.reference()['profiles']
    if variant in rows:
        return rows[variant]
    physical = control_reference(variant)
    profile = rows['extension_0']['profile'].copy()
    profile['predicted_openings'] = physical['openings']
    if variant == 'two_gaps':
        h = _Interval(*map(F, profile['entry_nm']))
        total = _exact(F(3, 16)) + h + h + h + h
        profile['closed_nm'] = [str(total.lower), str(total.upper)]
        profile['midpoint_lateral_exit'] = False
    return dict(physical=physical, profile=profile)


def _side_limits(row):
    profile = row['profile']
    left = _Interval(*map(F, profile['entry_nm']))
    right = _exact(LENGTH) - _Interval(*map(F, profile['exit_nm']))
    locations = row['physical']['locations']
    if 'first' in locations:
        return {
            locations['first']['opening']: (left, _exact(F(9, 16)) - left),
            locations['second']['opening']: (_exact(F(3, 4)) + left, right),
        }
    return {
        p['opening']: (left, right)
        for key, p in locations.items()
        if key not in ('entry', 'exit') and p['free']
    }


def _check_length(lo, hi, target, name):
    if not 0 <= hi - lo <= TOLERANCE or lo > target.upper or hi < target.lower:
        raise ValueError(f'Incorrect or unresolved {name}')


def _compare(result, row, mapping):
    # Only the receiving checks use the reference endpoints and gap heights.
    locations = row['physical']['locations']
    ends = [mapping[locations[k]['opening']] for k in ('entry', 'exit')]
    if result['terminals'] != ends or result['axis_nm'] != [
        ['0', '0', '0'],
        ['0', '0', '3/2'],
    ]:
        raise ValueError('Terminal assignment or chord changed')
    limits = _side_limits(row)
    lateral = {str(mapping[key]) for key in limits}
    measured = result['with_corners']
    if (
        set(mapping.values()) != set(ends) | set(map(int, lateral))
        or set(result['projected']) != lateral
        or set(measured['by_opening']) != lateral
    ):
        raise ValueError('Missing or unexpected lateral opening')
    for key, (entry, exit_) in limits.items():
        oid = str(mapping[key])
        low, high = map(F, result['projected'][oid])
        (span,) = measured['by_opening'][oid]
        a, b = map(F, span)
        _check_length(low * LENGTH, a * LENGTH, entry, 'lateral onset')
        _check_length(b * LENGTH, high * LENGTH, exit_, 'lateral end')
    target = row['profile']
    for key in ('entry_nm', 'exit_nm', 'closed_nm'):
        low, high = map(F, measured[key])
        _check_length(low, high, _Interval(*map(F, target[key])), key)
    state = 'escape' if target['midpoint_lateral_exit'] else 'enclosed'
    if measured['midpoint'] != state:
        raise ValueError('Incorrect midpoint access')


def _check_segments(source, segments, physical, mapping):
    # Use fresh power cells to identify the outlet for each swept segment.
    # Multiple windows can have identical axial projections.
    if not segments:
        return
    anchors = {}
    for i, segment in enumerate(segments):
        a, b = map(F, segment['span_t'])
        x, y, z = map(F, segment['displacement_nm'])
        height = LENGTH * (a + b) / 2
        anchors[str(i)] = point([x, y, z + height])
    checked = _measure(source, anchors)
    if checked['topology_sha256'] != physical['topology_sha256']:
        raise ValueError('Independent topology changed during replay')
    for key, loc in checked['locations'].items():
        if (
            not loc['free']
            or mapping.get(loc['opening']) != segments[int(key)]['opening']
        ):
            raise ValueError('Wrong lateral outlet at the segment endpoint')


def observe(
    variant: str, row: dict, backend: Literal['python', 'rust']
) -> tuple[dict, dict]:
    """Measure without labels, then bind each section to the checked and public exits."""
    source = control(variant) if variant in CONTROLS else square.model(variant)
    physical = row['physical']
    if source.digest != physical['model_sha256']:
        raise ValueError('Wrong reference model')
    network, raw = native_result(source, backend=backend)
    topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    result = route_enclosure.profile(source, data)
    graph = data.dfn.region_graph
    mapping = native._match_nodes_and_patches(source, graph, physical)
    _compare(result, row, mapping)
    _check_segments(source, result['segments'], physical, mapping)
    _check_public(topo, graph)
    (parent,) = (f for f in topo.values() if f.feature_type != 'mouth')
    depth = topo.get_feature_depth_profile(parent.feature_id)
    if set(mapping.values()) != set(depth['openings']):
        raise ValueError('Incomplete public opening profile')
    openings = {}
    patches = {o['id']: o['patch_ids'] for o in graph['openings']}
    for rid, oid in mapping.items():
        view = depth['openings'][oid]
        if list(view['patch_ids']) != list(patches[oid]):
            raise ValueError('Public opening has different patches')
        openings[rid] = dict(id=oid, mouth=view['mouth_id'], patches=view['patch_ids'])
    return dict(
        result_key=depth['result_key'],
        component_key=depth['component_key'],
        node_witnesses=len(graph['nodes']),
        parent=parent.feature_type,
        parent_id=parent.feature_id,
        openings=openings,
        profile=result,
    ), data.attribution


def survey() -> dict:
    """Replay both strict backends against the same eleven independent targets."""
    rows = {}
    controls = {}
    credits = {}
    for variant in (*square.VARIANTS, *CONTROLS):
        target = expected(variant)
        if variant in CONTROLS:
            controls[variant] = target
        observed, python = observe(variant, target, 'python')
        other, rust = observe(variant, target, 'rust')
        if observed != other:
            raise ValueError(f'Native backends disagree on {variant}')
        rows[variant] = observed
        credits[variant] = {'python': python, 'rust': rust}
    return dict(
        schema='topomt.benchlab.route-enclosure/1',
        protocol_sha256=DIGEST,
        reference_sha256=native.REFERENCE,
        scipy=version('scipy'),
        controls=controls,
        profiles=rows,
        scientific_attribution=credits,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new file for each observation')
    _write(args.output, survey())
