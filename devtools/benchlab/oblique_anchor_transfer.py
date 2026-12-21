"""Transfer the oblique separator search to off-center basin witnesses."""

import argparse
import gzip
import json
from fractions import Fraction as F
from pathlib import Path
from typing import Literal

from devtools.benchlab import oblique_separator as base
from devtools.benchlab import overhang_pass as overhang
from devtools.benchlab import raised_wall_pass as raised
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.surface_pass import _read
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.dfnd.core.probe_regions import ProbeAtlas

INPUT = '4f79caed59f2e6cde1b0a081738663ad6459c98c8575d8a33a50b4ebfb9cbe8c'
PROTOCOL = '503db488a83e9bf8dcd02c08a848962cd6e706d6c0c8a860791d01c4e0a1d15b'
REFERENCE = '6a12fd85e42d7485e166459290991054c258e3ee5a6d4c980b2dbf53a8675af4'


def _anchors(model: Model) -> dict[str, base.Anchors]:
    raw = json.loads(_read('oblique_anchor_input_v1.json', INPUT))
    _read('oblique_anchor_protocol.md', PROTOCOL)
    if raw['base_input_sha256'] != model.source_sha256:
        raise ValueError('This transfer depends on the frozen oblique wall')
    return {
        name: ((F(ax), F(ay)), (F(bx), F(by)))
        for name, ((ax, ay), (bx, by)) in raw['anchors_xy_nm'].items()
    }


def _check(model: Model, anchors: dict[str, base.Anchors], height: F) -> dict:
    positions = {
        f'{name}_{i}': point((*xy, height))
        for name, pair in anchors.items()
        for i, xy in enumerate(pair)
    }
    pairs = [(f'{name}_0', f'{name}_1') for name in anchors]
    topology = CheckedTopology(model, topology_certificate(model))
    answers = topology.query_anchors(anchors=positions, pairs=pairs)
    return dict(
        height_nm=str(height),
        certificate_sha256=answers['topology_certificate_sha256'],
        connected={
            name: row['connected']
            for name, row in zip(anchors, answers['pairs'], strict=True)
        },
    )


def reference() -> dict:
    """Independently check the slab and cap queries for every anchor pair."""
    model, cfg, _, _ = base.fixture()
    anchors = _anchors(model)
    low, high = cfg['window_nm']
    if not all(
        segment_is_free(model, point((*xy, low)), point((*xy, high)))
        for pair in anchors.values()
        for xy in pair
    ):
        raise ArithmeticError('An anchor column leaves strict free space')
    width = cfg['slab_half_width_nm']
    heights = cfg['reference_heights_nm']
    slabs = [
        _check(overhang._span(model, z - width, z + width), anchors, z) for z in heights
    ]
    cap = _check(overhang._span(model, F(0), heights[2]), anchors, heights[2])
    for name in anchors:
        states = tuple(row['connected'][name] for row in slabs)
        expected = (
            (True,) * len(slabs) if name == 'same_basin' else overhang.REGISTERED_STATES
        )
        if states != expected or not cap['connected'][name]:
            raise ArithmeticError(f'The independent model disagrees for {name}')
    return dict(
        model_sha256=model.digest,
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        separator_reference_sha256=base.REFERENCE,
        slabs=slabs,
        capped_at_closure=cap,
    )


def read_reference() -> dict:
    """Read the frozen independent anchor certificate receipts."""
    return json.loads(
        gzip.decompress(
            _read(
                'oblique_anchor_reference_v1.json.gz',
                REFERENCE,
            )
        )
    )


def _compare_order(forward: dict, reverse: dict) -> None:
    if forward['status'] != reverse['status'] or len(forward['proposals']) != len(
        reverse['proposals']
    ):
        raise ArithmeticError('Anchor order changed the search outcome')
    for a, b in zip(forward['proposals'], reverse['proposals'], strict=True):
        expected = dict(a)
        if 'native_bands' in a:
            expected['native_bands'] = [
                dict(row, endpoint_pieces=row['endpoint_pieces'][::-1])
                for row in a['native_bands']
            ]
        if expected != b:
            raise ArithmeticError('Reversing anchors altered the plane evidence')


def observe(ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Replay the selection and compare each query to the independent reference."""
    model, cfg, _, plane = base.fixture()
    if (
        ref['model_sha256'],
        ref['input_sha256'],
        ref['protocol_sha256'],
        ref['separator_reference_sha256'],
    ) != (model.digest, INPUT, PROTOCOL, base.REFERENCE):
        raise ValueError('The anchor reference identities differ from the study')
    anchors = _anchors(model)
    window = cfg['window_nm']
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    original = base.read_reference()
    result: dict[str, dict] = {}
    for name, pair in anchors.items():
        row = base.select(model, pair, window, backend=backend)
        if name == 'same_basin':
            if row['status'] != 'unresolved':
                raise ArithmeticError('Found a separator within the same basin')
        else:
            if row['status'] != 'resolved':
                raise ArithmeticError(f'Did not recover one plane for {name}')
            (chosen,) = row['selected']
            if dict(
                normal=chosen['normal'], offset_nm=chosen['offset_nm']
            ) != base._plane_record(plane) or not base._transitions_agree(
                chosen, original['transition_heights_nm']
            ):
                raise ArithmeticError(f'The separator events differ for {name}')
        sections = []
        for slab in ref['slabs']:
            height = F(slab['height_nm'])
            memberships = raised._on_slice(
                model, atlas, raised._section(model, atlas, height), pair, height
            )
            connected = memberships[0] == memberships[1]
            if connected != slab['connected'][name]:
                raise ArithmeticError(
                    f'Native and independent sections differ for {name}'
                )
            sections.append(
                dict(
                    height_nm=str(height),
                    connected=connected,
                    endpoint_pieces=memberships,
                )
            )
        result[name] = dict(selection=row, sections=sections)
    a, b = anchors['rising_pair']
    reverse = base.select(model, (b, a), window, backend=backend)
    _compare_order(result['rising_pair']['selection'], reverse)
    result['rising_pair_reversed'] = reverse
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('reference', 'observe'))
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    _write(
        args.output,
        reference()
        if args.stage == 'reference'
        else observe(read_reference(), backend=args.backend),
    )
