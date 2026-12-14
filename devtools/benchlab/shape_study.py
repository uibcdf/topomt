"""Check shape and centroid accessibility on fixed BenchLab supports."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import local_moments as inputs
from devtools.benchlab import shape_bounds
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import native_data
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify.geometry import point_is_free
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.data import DFNDData

PROTOCOL = '131bb96c7959752b28f992aa218f518f766b037b6993abca76f6e596a1b1a27c'
MOMENTS = {
    'separated_gates': '5138ec706aad3e4de61e40917dfb88eea1453e4100eb547ef2a15e6d0acd6397',
    'narrow_interval': '9413e8158664f2ec8e71d8ba9c4d452d3afc75f54197a210309e32c8996c3259',
    'throat_first': 'ea9c494cec78b869d6e5c7f117a37c2237671779d92fd62e47871aafca360e47',
}


def locate(data: DFNDData, p: tuple) -> dict:
    """Locate an exact position and reject a changed coordinate representation."""
    row = locate_anchor(data, puw.quantity(list(p), 'nm'), backend='python')
    if (
        tuple(map(F, row['anchor_nm'])) != p
        or row['fit'] != 'free'
        or row['component_id'] is None
    ):
        raise ValueError('No checked free anchor at the supplied point')
    return row


def witness(model: Model, data: DFNDData, node: int) -> dict:
    """Retain an original DFN witness with separate clearance and ownership checks."""
    graph = data.dfn.region_graph
    if graph is None:
        raise ValueError('Strict graph required')
    entry = graph['nodes'][node]
    p = point(list(map(F, entry['witness_nm'])))
    loc = locate(data, p)
    if (
        not point_is_free(model, p)
        or node not in loc['region_ids']
        or loc['component_id'] != entry['component_id']
    ):
        raise ValueError('Witness lost its original free region')
    return dict(node=node, component=entry['component_id'], point_nm=list(map(str, p)))


def observation(
    model: Model,
    data: DFNDData,
    raw: tuple,
    *,
    boxes: list[Box] | None = None,
    component: int | None = None,
) -> dict:
    """Separate the statistical centroid from a point usable on this support."""
    shape = shape_bounds.describe(raw)
    center = shape['center_nm']
    status = shape_bounds.clearance(model, center, boxes)
    location: dict = dict(status=status)
    if status == 'free':
        p = point([(F(lo) + F(hi)) / 2 for lo, hi in center])
        owner = locate(data, p)['component_id']
        if component is not None and owner != component:
            location = dict(status='other_component', component=owner)
        else:
            location = dict(status='free', component=owner, point_nm=list(map(str, p)))
    return dict(shape=shape, location=location)


def _archive(name):
    parent = inputs.transfer.CASE if name == 'separated_gates' else inputs.tube.CASE
    source = _read(parent / f'moments_{name}_v1.json.gz', MOMENTS[name])
    if (
        source['protocol_sha256'] != inputs.PROTOCOL
        or source['case'] != name
        or source['origin_nm'] != [0, 0, 0]
        or tuple(source['order']) != inputs.bounds.ORDER
    ):
        raise ValueError('Unexpected moments')
    return source['results']


def _profile(model, data, row):
    if (
        row['model_sha256'] != model.digest
        or row['key'] != data.dfn.parameters['result_key']
    ):
        raise ValueError('Frozen support changed')
    box = bounding_box(model)
    x = F(row['plane_nm'])
    clips = {
        'whole': None,
        'left': [Box(box.lower, point((x, *box.upper[1:])))],
        'right': [Box(point((x, *box.lower[1:])), box.upper)],
    }
    result = {}
    graph = data.dfn.region_graph
    for label, s in row['sections'].items():
        obs = observation(model, data, inputs._load(s['total']), boxes=clips[label])
        representatives = {}
        for node in graph['nodes']:
            i = node['id']
            owner = node['component_id']
            if owner in representatives or F(s['nodes'][str(i)][0][0]) <= 0:
                continue
            coordinate = F(node['witness_nm'][0])
            if (label == 'left' and coordinate > x) or (
                label == 'right' and coordinate < x
            ):
                continue
            representatives[owner] = witness(model, data, i)
        expected = {
            node['component_id']
            for node in graph['nodes']
            if F(s['nodes'][str(node['id'])][0][0]) > 0
        }
        if set(representatives) != expected:
            raise ValueError('Missing witness inside a measured support')
        result[label] = dict(
            **obs, witnesses=list(representatives.values()), key=row['key']
        )
    return result


def agree(rows: list[dict]) -> None:
    """Require common centroid, covariance and spectral bounds on the same region."""
    for field in ('center_nm', 'covariance_nm2', 'variance_nm2', 'spread_nm'):
        for column in zip(*(row[field] for row in rows), strict=True):
            if max(F(a) for a, b in column) > min(F(b) for a, b in column):
                raise ArithmeticError(f'No common {field}')


@attributed('dfnd', route='benchlab')
def paired() -> dict:
    """Replay all original whole and clipped shape measurements on the step 2 inputs."""
    archive = _archive('separated_gates')
    result = dict(sources=MOMENTS, gates={})
    for stage, (model, data) in inputs.gate_inputs().items():
        result['gates'][stage] = _profile(model, data, archive[stage])
    for name in ('narrow_interval', 'throat_first'):
        result[name] = {}
        for stage, row in _archive(name).items():
            meshes = []
            for key, base in [
                ('16', inputs.tube.parent.fixture(name)),
                ('20', inputs.tube.ref.fixture(name)),
            ]:
                original = row['meshes'][key]
                model = replace(base, probe=F(original['probe_nm']))
                meshes.append(
                    _profile(model, native_data(model, backend='python'), original)
                )
            for section in meshes[0]:
                agree([m[section]['shape'] for m in meshes])
                if (
                    meshes[0][section]['location']['status']
                    != meshes[1][section]['location']['status']
                ):
                    raise ArithmeticError('Different eligibility on equivalent meshes')
            result[name][stage] = meshes[0]
    return result


def run(case: str, *, probe: float | None = None) -> dict:
    """Bind one observation to the shape study protocol."""
    if probe is not None and (
        case not in ('oblate_void', 'void_with_island') or probe not in (1.4, 2.2)
    ):
        raise ValueError('Only a registered cavity probe may be selected')
    protocol = Path(__file__).resolve().parents[2] / 'devguide/DFND/shape_protocol.md'
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed shape protocol')
    if case == 'paired':
        result = paired()
    elif case in ('wide', 'tight'):
        from devtools.benchlab.chamber_shape import chamber

        result = chamber(case)
    elif case == 'seams':
        from devtools.benchlab.chamber_shape import seams

        result = seams()
    else:
        from devtools.benchlab.cavity_shape import cavity

        result = cavity(case, probe=probe)
    return dict(
        schema='topomt.benchlab.shape/1',
        case=case,
        protocol_sha256=PROTOCOL,
        origin_nm=[0, 0, 0],
        backend='python',
        width_limit=str(shape_bounds.WIDTH),
        sine_limit=str(shape_bounds.SIN_LIMIT),
        results=result,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        'case',
        choices=['paired', 'wide', 'tight', 'seams', 'oblate_void', 'void_with_island'],
    )
    parser.add_argument('output', type=Path)
    parser.add_argument(
        '--probe', type=float, choices=(1.4, 2.2), help='Cavity probe radius in Å'
    )
    args = parser.parse_args()
    _write(args.output, run(args.case, probe=args.probe))
