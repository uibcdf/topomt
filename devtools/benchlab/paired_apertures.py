"""Test window ranking where a bent arm has two comparable apertures."""

import argparse
import gzip
import json
from contextlib import nullcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

from devtools.benchlab import motif_qualification as capture
from devtools.benchlab.atomic_junction_reference import vacant_sites
from devtools.benchlab.elbow_evaluation import changed_balls_clear_box, paths_are_free
from devtools.benchlab.four_window_elbows import CASE
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.nonaxial_window_selection import _interval, check_cuts
from devtools.benchlab.ranked_window import select_by_area
from devtools.benchlab.relocated_window import _profile, _resize_ring
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.shape_study import locate
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.benchlab.window_shape import PROBE
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd import region_graph

PROTOCOL = 'de37c3ccbc2a35d298bd9fd3457f123b4399d6d00b1602fdcb93d23af547f7c6'
PROTOCOL_PATH = CASE / 'paired_apertures_protocol.md'
NEAR = F(3, 4)
REMOTE = F(7, 4)
CASES = ('repeated', 'widened_remote')


def _bent_lattice(bend: int, protocol: str) -> tuple[Model, dict[str, list[Point]]]:
    """Build the four-arm lattice with a configurable first leg."""
    origin = (0, 0, 0)
    legs = {
        'west': [origin, (-2, 0, 0)],
        'north': [origin, (0, 2, 0)],
        'south': [origin, (0, -2, 0)],
        'turned': [origin, (bend, 0, 0), (bend, 2, 0)],
    }
    holes = vacant_sites(
        [segment for route in legs.values() for segment in pairwise(route)]
    )
    sites = product(range(-2, bend + 2), range(-2, 3), range(-1, 2))
    atoms = tuple(
        Atom(
            i,
            point([F(v, 4) for v in site]),
            F(1, 16) if site in ((0, 0, -1), (0, 0, 1)) else F(1, 8),
        )
        for i, site in enumerate(sites)
        if site not in holes
    )
    hull = Box(
        point((F(-1, 2), F(-1, 2), F(-1, 4))),
        point((F(bend + 1, 4), F(1, 2), F(1, 4))),
    )
    if not set(hull.vertices) <= {atom.center for atom in atoms}:
        raise ValueError(
            'The registered lattice does not support its atomic-center hull'
        )
    source = Model(atoms, PROBE, hull, protocol, interpretation='received_binary64_nm')
    source = _resize_ring(source, F(1, 4), F(1, 16))
    paths = {
        name: [point([F(value, 4) for value in node]) for node in route]
        for name, route in legs.items()
    }
    return source, paths


def geometry() -> tuple[dict[str, Model], dict[str, list[Point]]]:
    """Construct identical axial neighborhoods, then widen the remote ring."""
    if sha256(PROTOCOL_PATH.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed paired aperture protocol')
    source, paths = _bent_lattice(9, PROTOCOL)
    for aperture in (NEAR, REMOTE):
        source = _resize_ring(source, aperture - F(1, 4), F(3, 32))
        source = _resize_ring(source, aperture + F(1, 4), F(19, 128))
    models = {
        'repeated': source,
        'widened_remote': _resize_ring(source, REMOTE, F(15, 128)),
    }
    return models, paths


def chamber_box() -> Box:
    """Return the independently declared central box ending at the near ring."""
    lo, hi = F(-1, 4), F(1, 4)
    return Box(point((lo, lo, lo)), point((NEAR, hi, hi)))


def predict() -> dict:
    """Freeze the rankings before constructing the checked partitions."""
    models, paths = geometry()
    start = perf_counter()
    cache: dict = {}
    cases = {}
    for name, source in models.items():
        profile = _profile(source, paths['turned'][1][0], cache)
        cases[name] = dict(profile, area_rank=select_by_area(profile['stations']))
    return dict(
        schema='topomt.benchlab.paired-apertures/1',
        protocol_sha256=PROTOCOL,
        cases=cases,
        profile_seconds=perf_counter() - start,
    )


def _checked_volume(values: tuple, reference: list[str]) -> list[str]:
    """Check a public volume against the specific support measured independently."""
    lo, hi = (F(puw.get_value(v, to_unit='nm**3')) for v in values)
    ref_lo, ref_hi = _interval(reference)
    if max(lo, ref_lo) > min(hi, ref_hi) or max(hi - lo, ref_hi - ref_lo) > F(1, 10**9):
        raise ArithmeticError(
            'The public Chamber volume disagrees with the checked interval'
        )
    return list(map(str, (lo, hi)))


def _public_extents(
    source: Model,
    backend: str,
    core: Point,
    necks: dict,
    cuts: dict,
    *,
    include_sections: bool = False,
) -> dict:
    """Verify all nested volumes and the overall envelope on the parent Channel."""
    topo, raw, parents, _ = capture._capture(source, backend)
    return _captured_extents(
        topo,
        raw,
        parents,
        backend,
        core,
        necks,
        cuts,
        include_sections=include_sections,
    )


def _captured_extents(
    topo, raw, parents, backend, core, necks, cuts, *, include_sections
):
    """Check the alternatives on the same parent used for individual sections."""
    hit = locate(topo.dfnd, core)
    (parent,) = [
        feature for feature in parents if hit['region_ids'][0] in feature.region_ids
    ]
    before = capture._state(topo, raw), topo.to_records()
    fixed = [necks[name] for name in ('west', 'north', 'south')]
    ordered = sorted(cuts['candidates'], key=lambda row: F(row['east_plane_nm']))
    names = ['near', *(f'cut-{n}' for n in range(1, len(ordered) - 1)), 'remote']
    sections = dict(zip(names, ordered, strict=True))
    alternatives = {
        name: [
            (puw.quantity(list(p), 'nm'), tuple((x > 0) - (x < 0) for x in p))
            for p in (*fixed, point((F(row['east_plane_nm']), 0, 0)))
        ]
        for name, row in sections.items()
    }
    public = topo.evaluate_feature_chamber(
        parent.feature_id,
        puw.quantity(list(core), 'nm'),
        alternatives,
        include_volumes=True,
    )
    mouths = set(cuts['original_mouths'].values())
    extents = {
        name: item for item in public['extents'] for name in item['alternatives']
    }
    if (
        public['status'] != 'supported'
        or public['extent_status'] != 'multiple_extents'
        or len(public['extents']) != len(sections)
        or extents.keys() != sections.keys()
        or public['alternatives'].keys() != sections.keys()
        or any(
            row['status'] != 'admitted'
            or set(row['arms']) != mouths
            or set(row['separating_portals']) != mouths
            for row in public['alternatives'].values()
        )
        or before != (capture._state(topo, raw), topo.to_records())
    ):
        raise ArithmeticError(
            'The public Chamber query changed the checked ownership or parent'
        )
    by_cut = {
        row['east_plane_nm']: _checked_volume(
            extents[name]['volume_interval'], row['reference_volume_nm3']
        )
        for name, row in sections.items()
    }
    volumes = {}
    for kind, name in (
        ('common', 'common'),
        ('possible', 'possible'),
        ('disputed', 'variable'),
    ):
        volumes[kind] = _checked_volume(
            public['volume_intervals'][kind], cuts['envelope'][f'{name}_volume_nm3']
        )
    result = dict(
        feature_id=parent.feature_id,
        backend=backend,
        extent_status=public['extent_status'],
        volume_intervals_nm3=volumes,
    )
    if include_sections:
        result['cut_intervals_nm3'] = by_cut
    return result


def evaluate(predictions: Path, case: str, backends: tuple[str, ...]) -> dict:
    """Check the same two cuts on a declared matched geometry."""
    payload = predictions.read_bytes()
    frozen = json.loads(gzip.decompress(payload))
    if frozen['protocol_sha256'] != PROTOCOL:
        raise ValueError('The frozen ranking used a different protocol')
    models, paths = geometry()
    source, profile = models[case], frozen['cases'][case]
    ranked = profile['area_rank']
    if profile['source_sha256'] != source.digest or ranked != select_by_area(
        profile['stations']
    ):
        raise ValueError(
            'The frozen ranking does not describe the declared fixture and rule'
        )
    box = chamber_box()
    unchanged = changed_balls_clear_box(
        models['repeated'], models['widened_remote'], box
    )
    if not unchanged['certified']:
        raise ArithmeticError('The remote edit can reach the smaller chamber')
    start = perf_counter()
    core = paths['turned'][0]
    routes = paths_are_free(source, paths)
    chord_free = segment_is_free(source, core, paths['turned'][-1])
    if not all(routes.values()) or chord_free:
        raise ArithmeticError('The bent arm fails the independent route checks')
    necks = {
        'east': point((NEAR, 0, 0)),
        'west': point((box.lower[0], 0, 0)),
        'north': point((0, box.upper[1], 0)),
        'south': point((0, box.lower[1], 0)),
    }
    cuts = check_cuts(source, box, paths, necks, {NEAR, REMOTE}, backends)
    near_cut, remote_cut = cuts['candidates']
    both_have_checked_support = all(
        'reference_volume_nm3' in row for row in (near_cut, remote_cut)
    )
    stations = {row['position_nm']: row for row in profile['stations']}
    near, remote = (stations[str(x)] for x in (NEAR, REMOTE))
    near_area, remote_area = (_interval(row['area_nm2']) for row in (near, remote))
    if case == 'repeated':
        ranking_ok = ranked['status'] == 'ambiguous' and max(
            near_area[0], remote_area[0]
        ) <= min(near_area[1], remote_area[1])
    else:
        ranking_ok = (
            ranked['selected_nm'] == str(NEAR) and near_area[1] < remote_area[0]
        )
    meets_criterion = (
        both_have_checked_support
        and _interval(remote_cut['excess_nm3'])[0] > 0
        and near_cut['part_openings'] == remote_cut['part_openings']
        and near['status'] == remote['status'] == 'supported'
        and ranking_ok
    )
    public = (
        _public_extents(source, backends[0], core, necks, cuts)
        if both_have_checked_support
        else None
    )
    return dict(
        schema='topomt.benchlab.paired-apertures.check/1',
        prediction_sha256=sha256(payload).hexdigest(),
        case=case,
        backends=list(backends),
        routes_free=routes,
        chord_free=chord_free,
        same_near_box=unchanged,
        ranked=ranked,
        meets_case_criterion=meets_criterion,
        public_chamber=public,
        verification_seconds=perf_counter() - start,
        **cuts,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--verify', type=Path, help='Score a frozen prediction archive')
    parser.add_argument('--case', choices=CASES, help='Matched geometry to verify')
    parser.add_argument(
        '--rust-library', type=Path, help='Isolated Rust clipper for verification'
    )
    args = parser.parse_args()
    if args.verify is None:
        _write(args.output, predict())
    else:
        if args.case is None:
            parser.error('--verify requires --case')
        extension = _load_extension(args.rust_library) if args.rust_library else None
        backends = ('python', 'rust') if extension is not None else ('python',)
        with (
            patch.object(region_graph, '_load_installed_extension', lambda: extension)
            if extension is not None
            else nullcontext()
        ):
            _write(args.output, evaluate(args.verify, args.case, backends))
