"""Relate repeated route visits to disjoint arm volumes in the open U."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import u_section_reference as ref
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.corridor_bins import _check_sum, _record, partition, visits
from devtools.benchlab.corridor_path import _opening, _pair, trace
from devtools.benchlab.exposed_walls import LIMIT, integrate
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _sum, native_result
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.shape_study import locate
from devtools.benchlab.wall_sections import _interval
from devtools.reference_validator.edge_volume import edge_volume_proposal
from devtools.reference_validator.model import Box, Model, decode_scalar, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify import verify
from devtools.reference_validator.verify._interval import _exact, _Interval, _sqrt
from devtools.reference_validator.verify.edge_volume import _angle
from devtools.reference_validator.volume_request import VolumeRequest
from topomt._ackredit import attributed
from topomt.dfnd.api import _topography_from_dfnd_result

PLAN = 'dd34663a2a350fe67e71353e456d5aca08bb13562a6370ac89014a3d632d005f'
LOW, HIGH = F('0.6083'), F('0.6084')
REFINED = {
    'common': ('bridge', 'joint'),
    'strip': ('low', 'strip', 'left_base', 'right_base'),
}


def divisions(model: Model) -> tuple[dict[str, Box], dict[str, Box]]:
    """Tile the original bounding box twice, bracketing the arm split in nm."""
    bounds = bounding_box(model)
    xmin, ymin, bottom = bounds.lower
    xmax, ymax, top = bounds.upper
    bevel, lower, upper, cap = map(F, ('0.48', '0.6', '0.625', '0.95'))

    def band(a, b, x0=xmin, x1=xmax):
        return Box(point([x0, ymin, a]), point([x1, ymax, b]))

    coarse = {'common': band(bottom, lower), 'strip': band(lower, upper)}
    fine = {
        'bridge': band(bottom, bevel),
        'joint': band(bevel, lower),
        'low': band(lower, LOW),
        'strip': band(LOW, HIGH),
    }
    for arm, x0, x1 in (('left', xmin, 0), ('right', 0, xmax)):
        fine[arm + '_base'] = band(HIGH, upper, x0, x1)
        for bins in (coarse, fine):
            bins[arm] = band(upper, cap, x0, x1)
            bins[arm + '_top'] = band(cap, top, x0, x1)
    return coarse, fine


def gap_area(model: Model, height: F) -> _Interval:
    """Integrate the central gap from onset up to a bracketing cut in nm²."""
    if model.digest != ref.model('window').digest:
        raise ValueError('Expected the frozen side window')
    if not LOW <= height <= HIGH:
        raise ValueError('Height outside the verified gap formula')
    a = F(0.15)
    r2 = (model.atoms[0].radius + model.probe) ** 2
    u = height - F(0.3)
    onset = _sqrt(r2 - a**2, 192)
    half = _sqrt(r2 - u**2, 192)

    def primitive(z, y):
        return _exact(2 * a) * z - z * y - _exact(r2) * _angle(z / y, 256)

    return primitive(_exact(u), half) - primitive(onset, _exact(a))


def _volumes(clipped, proof):
    # The default 128-bit receipt left the side-window U unresolved.
    # Increase arithmetic precision while preserving the original request.
    request = VolumeRequest(absolute_nm3=LIMIT)
    for bits in (256, 512):
        result = verify(
            clipped, edge_volume_proposal(clipped, proof, request, bits=bits)
        )
        if (
            result['precision_status']
            == result['per_region_volume_status']
            == 'resolved'
        ):

            def bounds(lo, hi):
                return _pair(_Interval(decode_scalar(lo), decode_scalar(hi)))

            return dict(
                bits=bits,
                volume_certificate_sha256=result['certificate_sha256'],
                volume_nm3=bounds(result['volume_lower'], result['volume_upper']),
                components=[
                    dict(id=r['region_id'], volume_nm3=bounds(r['lower'], r['upper']))
                    for r in result['regions']
                ],
            )
    raise ArithmeticError('Upper region volumes still unresolved at 512 bits')


def _upper(model, anchors, height):
    bounds = bounding_box(model)
    bottom = point([*bounds.lower[:2], height])
    clipped = replace(model, domain=Box(bottom, bounds.upper))
    proof = topology_certificate(clipped)
    result = _measure(clipped, anchors, proof=proof)
    owners = {key: v['region'] for key, v in result['locations'].items()}
    count = 1 if height == LOW else 2
    if (
        None in owners.values()
        or len(set(owners.values())) != result['regions']
        or result['regions'] != count
    ):
        raise ArithmeticError('Unexpected upper arm partition')
    if 'side' in owners and owners['side'] != owners['right']:
        raise ArithmeticError('Side window separated from right arm')
    if height == HIGH:
        result.update(_volumes(clipped, proof))
    return result


def _check_arms(fine, upper):
    volumes = {v['id']: _interval(v['volume_nm3']) for v in upper['components']}
    for key in ('left', 'right'):
        arm = _sum(fine[k]['volume'] for k in (key + '_base', key, key + '_top'))
        _pair(arm)
        if not agree(arm, volumes[upper['locations'][key]['region']]):
            raise ArithmeticError(
                f'Upper {key} volume differs from the independent region'
            )


def _window(model, fine):
    lower = _sum(fine[k]['hull'] for k in ('bridge', 'joint', 'low'))
    upper = lower + fine['strip']['hull']
    if not agree(lower, gap_area(model, LOW)) or not agree(
        upper, gap_area(model, HIGH)
    ):
        raise ArithmeticError('Partial window area differs from analytic integral')
    total = upper + fine['right_base']['hull'] + fine['right']['hull']
    return dict(
        total_nm2=_pair(total),
        shared_lower_nm2=_pair(lower),
        shared_upper_nm2=_pair(upper),
    )


def _route(topo, model, path, anchors, bins):
    data = getattr(topo, 'dfnd')
    graph = data.dfn.region_graph
    _check_public(topo, graph)
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    depth = topo.get_feature_depth_profile(parent.feature_id)
    ids = {name: _opening(graph, locate(data, p)) for name, p in anchors.items()}
    if len(set(ids.values())) != len(anchors) or set(ids.values()) != set(
        depth['openings']
    ):
        raise ArithmeticError('Endpoint map misses an original opening')
    mouths = {k: depth['openings'][oid]['mouth_id'] for k, oid in ids.items()}
    if (
        parent.feature_type != 'channel'
        or None in mouths.values()
        or len(set(mouths.values())) != len(ids)
    ):
        raise ArithmeticError('Expected distinct mouths of a single channel')
    route = trace(model, data, path)
    if (
        route['openings'] != [ids['left'], ids['right']]
        or route['component'] != depth['component_id']
    ):
        raise ArithmeticError('The supplied path changed its owner or endpoints')
    visits_out = visits(model, path, bins)
    back = visits(model, path[::-1], bins)
    for a, b in zip(visits_out, reversed(back), strict=True):
        if a['bin'] != b['bin'] or not agree(
            _interval(a['length_nm']), _interval(b['length_nm'])
        ):
            raise ArithmeticError('The path is not reversible')
    if not agree(
        _interval(visits_out[-1]['end_nm']), _interval(route['metrics']['length_nm'])
    ):
        raise ArithmeticError('Visits do not cover the route')
    return dict(
        parent=parent.feature_id,
        family=parent.feature_type,
        component_key=depth['component_key'],
        openings=ids,
        mouths=mouths,
        route=route,
        visits=visits_out,
    )


@attributed('dfnd', route='benchlab')
def profile(name: str) -> dict:
    """Check one U variant and preserve both partitions with the verified path.

    Parameters
    ----------
    name
        Either 'original' or 'window'.

    Returns
    -------
    dict
        Route, arm volumes, positive wall and hull support and reference
        receipts in nm, nm³ and nm².

    Raises
    ------
    ValueError
        The protocol, case or source geometry is inconsistent.
    ArithmeticError
        Opening identity, integral or partition checks fail.
    """
    if sha256((ref.CASE / 'arm_protocol.md').read_bytes()).hexdigest() != PLAN:
        raise ValueError('Changed arm protocol')
    model = ref.model(name)
    path = ref.path(model)
    anchors = dict(left=path[0], right=path[-1])
    if name == 'window':
        anchors['side'] = point([ref.SIDE, 0, F('0.75')])
    coarse_boxes, fine_boxes = divisions(model)
    network, raw = native_result(model, backend='python')
    topo = _topography_from_dfnd_result(None, network, raw)
    route = _route(topo, model, path, anchors, fine_boxes)
    data = getattr(topo, 'dfnd')
    whole = integrate(model)[0]
    whole['volume'] = whole['raw'][0]
    coarse = partition(model, data, coarse_boxes)
    fine = partition(model, data, fine_boxes)
    _check_sum(whole, coarse.values())
    _check_sum(whole, fine.values())
    for key, row in coarse.items():
        _check_sum(row, [fine[k] for k in REFINED.get(key, (key,))])
    window = _window(model, fine) if name == 'window' else {}
    lower = _upper(model, anchors, LOW)
    upper = _upper(model, anchors, HIGH)
    _check_arms(fine, upper)
    return dict(
        schema='topomt.benchlab.u-arms/1',
        case=name,
        model=model.digest,
        backend='python',
        protocol_sha256=PLAN,
        source_sha256=ref.RECEIPT,
        section_protocol_sha256=ref.PROTOCOL,
        probe_nm=str(model.probe),
        **route,
        coarse=_record(coarse),
        bins=_record(fine),
        whole={k: _pair(whole[k]) for k in ('volume', 'wall', 'hull')},
        below=lower,
        above=upper,
        window=window,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=ref.CASES)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a fresh output path')
    _write(args.output, profile(args.case))
