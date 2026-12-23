"""Trace volume and physical opening ancestry in the open well and groove."""

import argparse
import json
from contextlib import nullcontext
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from time import perf_counter
from typing import Literal
from unittest.mock import patch

from devtools.benchlab import single_opening
from devtools.benchlab.escape_cover import escape_cover
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.well_volume_partition import _capture_balances, _partition
from devtools.reference_validator.model import point
from devtools.reference_validator.power_cells import (
    reprobe_certificate,
    topology_certificate,
)
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.volume_request import VolumeRequest
from topomt.dfnd import region_graph

PROTOCOL = '3c2a96ebf85e75cbff782525715006123ee1ca6f61a632d836563c3d3c92a317'
CASES = {single_opening.WELL: 'axis', single_opening.GROOVE: 'midpoint'}
REFERENCE_BITS = {single_opening.WELL: 64, single_opening.GROOVE: 256}
Backend = Literal['python', 'rust']


def _checked_opening_links(
    original: list[dict],
    later: list[dict],
    inclusion: dict,
    low: CheckedTopology,
    high: CheckedTopology,
) -> list[dict]:
    low_ids = {row['id'] for row in original}
    high_ids = {row['id'] for row in later}
    links = inclusion['links']
    if (
        not inclusion['complete']
        or len(links) != len(later)
        or {row['larger_id'] for row in links} != high_ids
        or not {row['smaller_id'] for row in links} <= low_ids
    ):
        raise ValueError('Opening inclusion is incomplete')

    def positions(entries, prefix):
        return {
            f'{prefix}-{row["id"]}': point(list(map(F, row['witness_nm'])))
            for row in entries
        }

    old_points = positions(original, 'small')
    new_points = positions(later, 'large')
    low_locations = low.query_anchors(anchors=old_points | new_points, pairs=[])[
        'locations'
    ]
    high_locations = high.query_anchors(anchors=new_points, pairs=[])['locations']
    if any(
        row['point_state'] != 'free' or row['boundary_patch_id'] is None
        for row in (*low_locations.values(), *high_locations.values())
    ):
        raise ArithmeticError('An opening witness must be free on a checked patch')
    old_patches = {low_locations[n]['boundary_patch_id'] for n in old_points}
    new_patches = {row['boundary_patch_id'] for row in high_locations.values()}
    if len(old_patches) != len(original) or len(new_patches) != len(later):
        raise ArithmeticError(
            'Opening witnesses must identify distinct checked patches'
        )

    rows = []
    for link in links:
        old = f'small-{link["smaller_id"]}'
        new = f'large-{link["larger_id"]}'
        parent = low_locations[old]['boundary_patch_id']
        if low_locations[new]['boundary_patch_id'] != parent:
            raise ArithmeticError('The witnessed boundary ancestry differs')
        rows.append(
            dict(
                **link,
                smaller_reference_id=parent,
                larger_reference_id=high_locations[new]['boundary_patch_id'],
                witness_nm=list(map(str, new_points[new])),
            )
        )
    return rows


def study(
    case: str, backends: tuple[Backend, ...], *, starting_proof: dict | None = None
) -> dict:
    """Measure retained volume and verified boundary ancestry on the frozen panel."""
    protocol = (
        single_opening.STUDIES / single_opening.GROOVE / 'open_volume_protocol.md'
    )
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed open-volume protocol')
    anchor = CASES[case]
    bits = REFERENCE_BITS[case]
    (small, large), points = single_opening._reference(case)
    if small.atoms != large.atoms or small.domain != large.domain:
        raise ValueError('Reprobe requires one fixed model')
    anchors = {anchor: points[anchor]}
    request = VolumeRequest(absolute_nm3=F(1, 10**9))
    start = perf_counter()
    cover = escape_cover(small)
    if cover['status'] != 'no_trapping':
        raise ArithmeticError('The continuous escape control remains unresolved')
    proof = topology_certificate(small) if starting_proof is None else starting_proof
    checks = {
        small.probe: _measure_with_context(
            small, anchors, request, proof=proof, bits=bits
        )
    }
    for model in (replace(small, probe=F(0.18)), large):
        checks[model.probe] = _measure_with_context(
            model,
            anchors,
            request,
            proof=reprobe_certificate(small, proof, model),
            bits=bits,
        )
    ref_seconds = perf_counter() - start
    observations = []
    start = perf_counter()
    for backend in backends:
        captures, tree = _capture_balances(small, checks, backend, anchors=anchors)
        selected = _partition(tree, captures, checks, small.probe, anchor)
        if any(cut['volume_nm3']['enclosed'] != ['0', '0'] for cut in selected['cuts']):
            raise ArithmeticError(
                'The selected descendants disagree with the escape proof'
            )
        opening_lineage = []
        for (hi, lo), interval in zip(
            pairwise(tree['levels']), tree['intervals'], strict=True
        ):
            key_hi, key_lo = hi['result_key'], lo['result_key']
            links = _checked_opening_links(
                lo['openings'],
                hi['openings'],
                interval['openings'],
                checks[F(lo['probe_radius_nm'])][1],
                checks[F(hi['probe_radius_nm'])][1],
            )
            opening_lineage.append(
                dict(
                    larger_result_key=key_hi,
                    smaller_result_key=key_lo,
                    links=links,
                )
            )
        observations.append(
            dict(captures=captures, selected=selected, opening_lineage=opening_lineage)
        )
    if any(other != observations[0] for other in observations[1:]):
        raise ArithmeticError(
            'The strict backends disagree on open depression ancestry'
        )
    return dict(
        schema='topomt.benchlab.open-depression-volume/1',
        case=case,
        protocol_sha256=PROTOCOL,
        backends=list(backends),
        no_trapping_cover=cover,
        reference_bits=bits,
        reference={str(radius): ref for radius, (ref, _) in checks.items()},
        seconds=dict(reference=ref_seconds, dfnd=perf_counter() - start),
        **observations[0],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path)
    parser.add_argument('--starting-certificate', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    proof = (
        json.loads(args.starting_certificate.read_bytes())
        if args.starting_certificate
        else None
    )
    extension = _load_extension(args.rust_library) if args.rust_library else None
    backends: tuple[Backend, ...] = (
        ('python', 'rust') if extension is not None else ('python',)
    )
    with (
        patch.object(region_graph, '_load_installed_extension', lambda: extension)
        if extension is not None
        else nullcontext()
    ):
        _write(args.output, study(args.case, backends, starting_proof=proof))
