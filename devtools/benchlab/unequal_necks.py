"""Reproduce entrance-specific access to one chamber with two unequal necks."""

import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from math import ceil, floor
from pathlib import Path
from typing import Any

from devtools.reference_validator.edge_volume import edge_volume_proposal
from devtools.reference_validator.model import Atom, Box, Model, decode_scalar, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify import verify
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.volume_request import VolumeRequest

CASE = (
    Path(__file__).resolve().parents[2]
    / 'docs/content/benchlab/synthetic/chamber_with_unequal_necks'
)
INPUT_DIGEST = 'ff4ab2037c8bcd7ece13b2e36200eac39cbfb746aa6f8664fed2b39f3551fa24'


def read_input() -> dict[str, Any]:
    """Read the fixed positions, atomic radii, spatial sections and probe series."""
    raw = (CASE / 'input_v1.json').read_bytes()
    if sha256(raw).hexdigest() != INPUT_DIGEST:
        raise ValueError('Unequal-neck source differs from the frozen model')
    return json.loads(raw)


def model_at(probe_nm: float) -> Model:
    """Build the all-atom reference on the box spanned by the occupied corners."""
    atoms = tuple(
        Atom(i, point((x, y, z)), Fraction(r))
        for i, x, y, z, r in read_input()['atoms']
    )
    axes = tuple(zip(*(a.center for a in atoms), strict=True))
    hull = Box(point([min(axis) for axis in axes]), point([max(axis) for axis in axes]))
    if not set(hull.vertices) <= {a.center for a in atoms}:
        raise ValueError('The bounding box must equal the center hull')
    return Model(
        atoms,
        Fraction(probe_nm),
        hull,
        INPUT_DIGEST,
        interpretation='received_binary64_nm',
    )


def _slabs(model, source):
    return {
        row['name']: Box(
            point((row['x_nm'][0], *model.domain.lower[1:])),
            point((row['x_nm'][1], *model.domain.upper[1:])),
        )
        for row in source['sections']
    }


def _bounds(lower, upper):
    # Round outwards for portable records. Validate the delivered precision after rounding.
    scale = 10**15
    return [
        str(Fraction(floor(lower * scale), scale)),
        str(Fraction(ceil(upper * scale), scale)),
    ]


def reference_profile(probe_nm: float) -> dict[str, Any]:
    """Verify region-to-mouth incidence on the full hull and fit volume in each slab."""
    source = read_input()
    model = model_at(probe_nm)
    checked = CheckedTopology(model, topology_certificate(model))
    ends = source['mouth_points']
    anchors = {r['name']: point(r['anchor_nm']) for r in source['sections']}
    pairs = [(n, e) for n in anchors for e in ends]
    queries = checked.query_anchors(
        anchors=anchors | {n: point(p) for n, p in ends.items()}, pairs=pairs
    )
    connected = {
        pair: result['connected']
        for pair, result in zip(pairs, queries['pairs'], strict=True)
    }
    locations = queries['locations']
    request = VolumeRequest(relative=Fraction(source['requested_relative_width']))
    sections = {}
    for name, slab in _slabs(model, source).items():
        # Artificial cut faces count positions only. Mouth ownership comes from the full hull.
        local = replace(model, domain=slab)
        receipt = verify(
            local, edge_volume_proposal(local, topology_certificate(local), request)
        )
        if receipt['n_components'] != 1 or receipt['precision_status'] != 'resolved':
            raise ValueError('Expected one connected, volume-resolved section')
        fit = _bounds(
            decode_scalar(receipt['volume_lower']),
            decode_scalar(receipt['volume_upper']),
        )
        if not request.satisfied(*map(Fraction, fit)):
            raise ValueError('Stored reference interval misses requested precision')
        ends_reached = [end for end in ends if connected[name, end]]
        sections[name] = dict(
            ends=ends_reached,
            region=locations[name]['region_id'],
            fit_nm3=fit,
            volume_certificate_sha256=receipt['certificate_sha256'],
        )
    return dict(
        probe_radius_nm=probe_nm,
        model_sha256=model.digest,
        topology_certificate_sha256=queries['topology_certificate_sha256'],
        n_regions=checked.result['n_components'],
        n_openings=checked.result['n_boundary_patches'],
        end_openings={e: locations[e]['boundary_patch_id'] for e in ends},
        sections=sections,
    )
