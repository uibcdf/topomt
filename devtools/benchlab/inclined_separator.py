"""Infer a plane in the x-z family from the native wall of a DFN component."""

import argparse
import gzip
import json
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from typing import Literal

from devtools.benchlab import displaced_separator as displaced
from devtools.benchlab import inclined_overhang as inclined
from devtools.benchlab import oblique_separator as oblique
from devtools.benchlab import overhang_pass as overhang
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.benchlab.surface_pass import _read
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify.geometry import contains, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.probe_regions import ProbeAtlas
from topomt.dfnd.data import DFNDData

INPUT = '3f51cc7222b5c0b24a3b18f029dab7e9a8d70ec9e01e0356d4bf64f3bafbcc4b'
PROTOCOL = '3c451bb105d560937fe572310d237e44606134cf9b32f7e1b04a3683f49e8163'
REFERENCE = 'ce3fa0a542e9fc3302d97bb95405922c299cca7e61ef454503f40c25596a3aad'


def _reserved() -> tuple[Model, dict, tuple[F, F], inclined.Plane]:
    base, cfg, _, original_x = displaced.fixture()
    raw = json.loads(_read('inclined_selector_input_v1.json', INPUT))
    _read('inclined_selector_protocol.md', PROTOCOL)
    if base.source_sha256 != raw['base_input_sha256']:
        raise ValueError('The reserved wall requires the frozen displaced model')
    offset = F(raw['reserved_wall']['x_at_zero_nm'])
    lean = F(raw['reserved_wall']['lean'])
    atoms = tuple(
        replace(a, center=point((offset - lean * a.center[2], *a.center[1:])))
        if a.center[0] == original_x
        else a
        for a in base.atoms
    )
    if not set(base.domain.vertices) <= {a.center for a in atoms} or not all(
        contains(base.domain, a.center) for a in atoms
    ):
        raise ArithmeticError('The reserved wall changed the center hull')
    model = replace(base, atoms=atoms, source_sha256=INPUT)
    left, right = map(F, raw['reserved_witness_x_nm'])
    low, high = cfg['window_nm']
    if not all(
        segment_is_free(model, point((x, 0, low)), point((x, 0, high)))
        for x in (left, right)
    ):
        raise ArithmeticError(
            'A reserved witness leaves strict free space in the height window'
        )
    return model, cfg, (left, right), (offset, lean)


def _propose(
    sites: list[Atom], ends: tuple[F, F], window: tuple[F, F]
) -> dict[inclined.Plane, set[int]]:
    choices: dict[inclined.Plane, set[int]] = defaultdict(set)
    for a, b in combinations(sites, 2):
        ax, _, az = a.center
        bx, _, bz = b.center
        if az == bz:
            continue
        lean = (ax - bx) / (bz - az)
        offset = ax + lean * az
        if all(ends[0] < offset - lean * z < ends[1] for z in window):
            choices[offset, lean].update((a.source_id, b.source_id))
    return choices


def _score(model, atlas, ends, window, plane, support):
    row = dict(inclined._plane_record(plane), support_atoms=sorted(support))
    left, right = model.domain.lower[1], model.domain.upper[1]
    weight = 1 + plane[1] ** 2
    circles = inclined._circles(model, plane, window)
    carrier = [circle for circle in circles if circle.site in support]
    try:
        gaps = overhang._gap_witnesses(
            carrier, window[0], left, right, height_metric2=weight
        )
        if gaps:
            return dict(row, status='open_at_base')
        schedule = overhang._sweep_circles(
            circles, left, right, *window, height_metric2=weight
        )
        bands = inclined._native_bands(model, atlas, ends, plane, schedule)
    except (ArithmeticError, ValueError) as error:
        return dict(row, status='unresolved', reason=str(error))
    return dict(
        row,
        status='verified'
        if any(b['through_gap_indices'] for b in bands)
        else 'no_through_band',
        schedule=schedule,
        closures=list(displaced._reclosures(schedule)),
        native_bands=bands,
    )


def _search_context(
    model: Model,
    ends: tuple[F, F],
    window: tuple[F, F],
    *,
    backend: Literal['python', 'rust'],
) -> tuple[list[Atom], ProbeAtlas, dict]:
    if not isinstance(model.domain, Box) or not (
        model.domain.lower[0] < ends[0] < ends[1] < model.domain.upper[0]
        and model.domain.lower[2] <= window[0] < window[1] <= model.domain.upper[2]
    ):
        raise ValueError(
            'The search requires two ordered witnesses in a box and a valid height window'
        )
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    data = getattr(topo, 'dfnd', None)
    if not isinstance(data, DFNDData):
        raise ArithmeticError('The search requires a captured DFN')
    _check_model(data, model)
    a, b = [puw.quantity([x, 0, sum(window) / 2], 'nm') for x in ends]
    route = topo.get_point_passage(a, b, backend=backend)
    if route['status'] != 'connected':
        raise ValueError('The search requires witnesses in one finite component')
    component = f'WET-{route["start"]["component_id"]}'
    (parent,) = [
        feature
        for feature in topo.values()
        if feature.feature_type != 'mouth'
        and getattr(feature, 'component_id', None) == component
    ]
    wall = topo.get_feature_wall_areas(parent.feature_id)['atoms']
    sites = oblique._wall_sites(model, wall, window)
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    return (
        sites,
        atlas,
        dict(
            component_id=component,
            wall_atoms=[site.source_id for site in sites],
            finite_route=dict(status=route['status'], route=route['route']),
            source_attribution=data.attribution,
        ),
    )


def _search_result(rows: list[dict], context: dict) -> dict:
    verified = [row for row in rows if row['status'] == 'verified']
    return dict(
        status='resolved'
        if len(verified) == 1
        else 'ambiguous'
        if verified
        else 'unresolved',
        selected=verified,
        proposals=rows,
        **context,
    )


def select(
    model: Model,
    ends: tuple[F, F],
    window: tuple[F, F],
    *,
    backend: Literal['python', 'rust'],
) -> dict:
    """Return all supported x-z planes with a closed base and verified passage."""
    sites, atlas, context = _search_context(model, ends, window, backend=backend)
    rows = [
        _score(model, atlas, ends, window, plane, support)
        for plane, support in sorted(_propose(sites, ends, window).items())
    ]
    return _search_result(rows, context)


def reference() -> dict:
    """Independently check contacts and spatial connectivity of the reserved wall."""
    model, cfg, ends, plane = _reserved()
    z_values, width = cfg['reference_heights_nm'], cfg['slab_half_width_nm']
    slabs = [
        displaced._check_volume(overhang._span(model, z - width, z + width), ends, z)
        for z in z_values
    ]
    cap = displaced._check_volume(
        overhang._span(model, F(0), z_values[2]), ends, z_values[2]
    )
    return dict(
        model_sha256=model.digest,
        protocol_sha256=PROTOCOL,
        plane=inclined._plane_record(plane),
        contacts_nm=[
            inclined._event(model, plane, ids, upper)
            for ids, upper in inclined.CONTACTS
        ],
        northern_reclosure_contacts_nm=[
            inclined._event(model, plane, (7, 17), upper) for upper in (False, True)
        ],
        slabs=slabs,
        diagnostic_slabs=[],
        capped_at_third_height=cap,
    )


def read_reference() -> dict:
    """Read the frozen independent reference for the reserved wall."""
    return json.loads(
        gzip.decompress(_read('inclined_selector_reference_v1.json.gz', REFERENCE))
    )


def observe(ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Apply the search before consulting the independent plane references."""
    model, cfg, ends, _ = _reserved()
    if (ref['model_sha256'], ref['protocol_sha256']) != (model.digest, PROTOCOL):
        raise ValueError('The reference is for a different reserved wall')
    fixtures = {
        'reclosing': inclined.fixture('reclosing'),
        'overlapping': inclined.fixture('overlapping'),
        'reserved': (model, cfg, ends, None),
        'vertical': displaced.fixture(),
        'yawed': oblique.fixture(),
    }
    rows = {
        name: select(case, case_ends, case_cfg['window_nm'], backend=backend)
        for name, (case, case_cfg, case_ends, _) in fixtures.items()
    }
    expected = dict(inclined.read_reference()['models'], reserved=ref)
    for name, truth in expected.items():
        row = rows[name]
        if row['status'] != 'resolved':
            raise ArithmeticError(f'The independent plane was not resolved for {name}')
        (chosen,) = row['selected']
        plane = F(chosen['x_at_zero_nm']), F(chosen['lean'])
        if inclined._plane_record(plane) != truth['plane']:
            raise ArithmeticError(
                f'The inferred plane differs from the reference for {name}'
            )
        case, case_cfg, case_ends, _ = fixtures[name]
        inclined._check_schedule(chosen['schedule'], truth)
        verified = inclined._native_sections(
            case, case_cfg, case_ends, plane, chosen['schedule'], truth
        )
        row['registered'] = verified['registered']
    return rows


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
