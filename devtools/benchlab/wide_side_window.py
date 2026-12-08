"""Certify a wide interior window using the complete hull and its upper half."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

from devtools.benchlab.atomic_junction_reference import LAB, lattice_model
from devtools.benchlab.side_arm_reference import PAIRS
from devtools.benchlab.side_arm_reference import fixture as narrow_fixture
from devtools.reference_validator.model import Box, Model, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import segment_is_free

CASE = LAB / 'channel_with_wide_blind_side_arm'
INPUT_SHA = '7f5ba17944b69acca299280baa0a3ce869ab3084086ab834ee6fc81c444def5f'
PROTOCOL_SHA = 'a9282a3bf9eb256fcaa2fb5b22775936a0136dff0c834c893c7436a3c0b8cecf'


def fixture(state: str) -> tuple[Model, dict]:
    """Construct the matched lattice with stable source atom identifiers."""
    raw = (CASE / 'input_v1.json').read_bytes()
    if sha256(raw).hexdigest() != INPUT_SHA:
        raise ValueError('Wide-window fixture changed')
    if sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL_SHA:
        raise ValueError('Wide-window protocol changed')
    cfg = json.loads(raw)
    if sha256((CASE / cfg['parent']).read_bytes()).hexdigest() != cfg['parent_sha256']:
        raise ValueError('Parent fixture changed')
    if state not in ('wide', 'plugged'):
        raise ValueError('Expected a wide or plugged gate')
    model, parent, holes = narrow_fixture(
        cfg['base_state'] if state == 'wide' else cfg['plugged_state']
    )
    if state == 'wide':
        extra = tuple(cfg['additional_vacancy'])
        if extra in holes:
            raise ValueError('The atom to be removed is already absent')
        model = lattice_model(
            parent, holes | {extra}, record_digest(dict(input=INPUT_SHA, state=state))
        )
    return model, {
        **parent,
        'anchors': {**parent['anchors'], **cfg['registration_points_lattice']},
    }


def reference(state: str) -> dict:
    """Check all transverse windows independently of DFND and its mesh."""
    model, cfg = fixture(state)
    spacing = Fraction(cfg['spacing_nm'])
    x, y, z = cfg['half_grid']
    section = cfg['transverse_y']
    upper_boundary = {
        (i, j, k)
        for i, j, k in product(
            range(-x, x + 1), range(section, y + 1), range(-z, z + 1)
        )
        if abs(i) == x or j == y or abs(k) == z
    }
    sites = {tuple(v / spacing for v in a.center) for a in model.atoms}
    # Every point on an original upper hull face is within half a tile
    # diagonal of an occupied center, including tiles clipped by the cut.
    if (
        not upper_boundary <= sites
        or min((a.radius + model.probe) ** 2 for a in model.atoms) < spacing**2 / 2
    ):
        raise ValueError('Cannot assign every upper boundary opening to the cut plane')
    upper = replace(
        model,
        domain=Box(
            point([-x * spacing, section * spacing, -z * spacing]),
            point([x * spacing, y * spacing, z * spacing]),
        ),
    )

    def xyz(v):
        return point([Fraction(k) * spacing for k in v])

    anchors = {name: xyz(v) for name, v in cfg['anchors'].items()}
    full = CheckedTopology(model, topology_certificate(model))
    query = full.query_anchors(anchors=anchors, pairs=PAIRS)
    half = CheckedTopology(upper, topology_certificate(upper))
    cut = half.query_anchors(
        anchors={'left': xyz((-1, section, 0)), 'middle': xyz((0, section, 0))},
        pairs=[],
    )
    lines = [
        (xyz((-1, 0, 0)), xyz((-1, 2, 0))),
        (xyz((0, 0, 0)), xyz((0, 2, 0))),
        (xyz((-1, section, 0)), xyz((0, section, 0))),
        (anchors['left_below'], anchors['left_above']),
        (anchors['middle_below'], anchors['middle_above']),
    ]
    return dict(
        state=state,
        input_sha256=INPUT_SHA,
        protocol_sha256=PROTOCOL_SHA,
        model_sha256=model.digest,
        upper_model_sha256=upper.digest,
        regions=full.result['n_components'],
        openings=full.result['n_boundary_patches'],
        locations=query['locations'],
        connected={
            '_'.join(p): v['connected']
            for p, v in zip(PAIRS, query['pairs'], strict=True)
        },
        topology_certificate_sha256=query['topology_certificate_sha256'],
        section_certificate_sha256=cut['topology_certificate_sha256'],
        upper_hull_covered=True,
        upper_hull_sites=len(upper_boundary),
        upper_regions=half.result['n_components'],
        window_count=half.result['n_boundary_patches'],
        window_centers=cut['locations'],
        free_segments={
            k: segment_is_free(model, a, b)
            for k, (a, b) in zip(
                ('left_axis', 'middle_axis', 'across', 'left_track', 'middle_track'),
                lines,
                strict=True,
            )
        },
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(
            {s: reference(s) for s in ('wide', 'plugged')}, indent=1, sort_keys=True
        )
        + '\n'
    )
