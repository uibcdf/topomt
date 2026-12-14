"""Check deterministic transverse centering against frozen BenchLab routes."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from time import process_time

from devtools.benchlab import axial_path as parent
from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab import corridor_path as route
from devtools.benchlab import throat_volumes as tube
from devtools.benchlab import transverse_center as center
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.endpoint_bound import check
from devtools.benchlab.geometric_votes import _write
from devtools.reference_validator.model import Model, decode_point, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import _squared
from topomt._ackredit import attributed

PROTOCOL = '2cff4ba71ac9ebe6e4a14a5ea1529a6ae0c56c7b1b0a73f5f9d21626dcaeb750'
PARENT = 'b38658ed1e55b509da07f9eb1433e7ca480e3fb7431d654eaef6c3ea05bd4fb4'
CASE = 'curved_tube_120'


def sources() -> dict:
    """Authenticate the two protocols, reference geometry and saved routes."""
    for path, digest in (
        (tube.CASE / 'centering_protocol.md', PROTOCOL),
        (tube.CASE / 'axial_path_protocol.md', parent.PROTOCOL),
        (catalog.STUDIES / CASE / 'reference_v1.json', parent.BEND),
    ):
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f'Changed source {path.name}')
    return _read(tube.CASE / 'axial_path_v1.json.gz', PARENT)


def _square(model, seed):
    section = center.station(model, seed, (1, 0, 0))
    # Each square ring attains its maximum at the axis. The inserted
    # sites are strictly buried in the original balls.
    lo, hi = map(F, section['bounds_nm'])

    rings = [
        ((seed[0] - a.center[0]) ** 2 + F(9, 32), a.radius) for a in model.atoms[:16]
    ]
    if (
        not section['resolved']
        or any((lo + r) ** 2 > d2 for d2, r in rings)
        or all((hi + r) ** 2 < d2 for d2, r in rings)
    ):
        raise ArithmeticError('Section missed the exact on-axis maximum')
    return section


def straight(inputs: dict) -> dict:
    """Bound all seven original sections and repeat the displaced throat."""
    result = {}
    for name, states in inputs['straight'].items():
        meshes = {}
        for factory in (tube.parent, tube.ref):
            model = factory.fixture(name)
            sites = str(len(model.atoms))
            if model.digest != states['start']['meshes'][sites]['model_sha256']:
                raise ValueError('Different four-ring model')
            if sites == '20':
                tube.ref.central_cell(model)
            stations = [_square(model, point((F(i, 4), 0, 0))) for i in range(-3, 4)]
            offset = _square(model, point((F(-1, 4), F(1, 1000), 0)))
            meshes[sites] = dict(
                model_sha256=model.digest,
                probe_nm=str(model.probe),
                stations=stations,
                offset=offset,
            )
        result[name] = meshes
    return result


def bend_model() -> Model:
    """Rebuild the original 1.4 angstrom atomic-center hull."""
    receipt = catalog.read_reference(CASE)
    (profile,) = [r for r in receipt['profiles'] if float(r['probe_angstroms']) == 1.4]
    return catalog_hull_model(catalog.PDBS[CASE], receipt, profile)


def _path(metrics):
    return [point(list(map(F, p))) for p in metrics['points_nm']]


def _spacing(path):
    return [route._pair(_sqrt(_squared(a, b), 192)) for a, b in zip(path, path[1:])]


def refine(model: Model, start: dict, *, segments: int, span: int) -> dict:
    """Propose a simultaneous update and check the intervening strip."""
    if segments not in (8, 16) or span not in (1, 2):
        raise ValueError('Unregistered segment count or tangent scale')
    seed = _path(start)
    if len(seed) != 9 or not start['clear']:
        raise ValueError('Expected a clear eight-segment route')
    if segments == 16:
        seed = [
            p
            for a, b in zip(seed, seed[1:])
            for p in (a, point([(x + y) / 2 for x, y in zip(a, b, strict=True)]))
        ] + [seed[-1]]
    stations = []
    for i in range(1, segments):
        tangent = center._minus(seed[min(i + span, segments)], seed[max(i - span, 0)])
        stations.append(center.station(model, seed[i], tangent))
    proposed = [seed[0], *map(center.coordinates, stations), seed[-1]]
    metrics = route.measure(model, proposed)
    return dict(
        segments=segments,
        span=span,
        stations=stations,
        seed_spacing_nm=_spacing(seed),
        spacing_nm=_spacing(proposed),
        metrics=metrics,
        strip_clear=center.strip_is_free(model, seed, proposed),
    )


def improves(trial: dict, incumbent: dict) -> bool:
    """Admit only a checked route with a strict gain over the complete incumbent."""
    metrics = trial['metrics']
    return bool(
        trial['stations']
        and all(s['resolved'] for s in trial['stations'])
        and trial['strip_clear']
        and metrics['clear']
        and F(metrics['capacity_nm'][0]) > F(incumbent['capacity_nm'][1])
    )


def _identity(model, metrics):
    if route.measure(model, _path(metrics)) != metrics:
        raise ArithmeticError('Frozen route measurements changed')


def bend(inputs: dict) -> dict:
    """Select from matched-end trials and replay the winning DFN passage."""
    model = bend_model()
    saved = inputs['bent']['1.4']
    if (
        model.digest != saved['model_sha256']
        or inputs['bent']['3.0']['distance_routes']
    ):
        raise ValueError('Changed reference or high-probe abstention')
    (original,) = saved['distance_routes']
    control = {k: v for k, v in original['trials']['8'].items() if k != 'bands'}
    start = saved['matched_ends']['metrics']
    _identity(model, start)
    _identity(model, control)
    if _path(control)[1:-1] != _path(start)[1:-1]:
        raise ValueError('Endpoint matching changed the interior')
    selected, incumbent = 'seed', start
    trials = {}
    for n in (8, 16):
        for span in (1, 2):
            t = process_time()
            key = f'{n}x{span}'
            trial = refine(model, start, segments=n, span=span)
            trials[key] = trial
            if improves(trial, incumbent):
                selected, incumbent = key, trial['metrics']
            print(
                f'{key} {process_time() - t:.3f} s CPU, selected {selected}', flush=True
            )
    fixed = refine(model, control, segments=8, span=1)
    if improves(fixed, control):
        raise ArithmeticError('Exceeded the fixed endpoint bound')
    # The supplied interior participates only after the selection is frozen.
    supplied = saved['paths']['bend']['metrics']
    _identity(model, supplied)
    if any(incumbent['points_nm'][i] != supplied['points_nm'][i] for i in (0, -1)):
        raise ArithmeticError('Changed supplied endpoints')
    data = getattr(catalog.run(CASE, 1.4, backend='python'), 'dfnd')
    if data.dfn.parameters['result_key'] != saved['key']:
        raise ValueError('Different strict region graph')
    passage = parent._both_ways(model, data, _path(incumbent))
    if any(passage[k] != original[k] for k in ('openings', 'component')):
        raise ArithmeticError('Corridor identity changed')
    # Post-selection check. The frozen bend supplies only the required ends.
    (profile,) = [
        p
        for p in catalog.read_reference(CASE)['profiles']
        if float(p['probe_angstroms']) == 1.4
    ]
    ends = tuple(map(decode_point, profile['checked_paths']['end_chord']['points_nm']))
    endpoint = check(model, _path(incumbent), ends, 2)
    if endpoint['bound_nm'] != incumbent['capacity_nm']:
        raise ArithmeticError('Endpoint proof differs from the segment measurement')
    return dict(
        endpoint_proof=endpoint,
        model_sha256=model.digest,
        probe_nm=str(model.probe),
        key=saved['key'],
        trials=trials,
        selected=selected,
        passage=passage,
        original_ends=fixed,
        start=start,
        supplied=supplied,
    )


@attributed('dfnd', route='benchlab')
def replay() -> dict:
    """Bind the physical checks and DFN passage to the saved route experiment."""
    inputs = sources()
    return dict(
        schema='topomt.benchlab.centering/1',
        length_unit='nm',
        protocol_sha256=PROTOCOL,
        parent_sha256=PARENT,
        radius_gap_nm=str(center.GAP),
        grid=center.GRID,
        straight=straight(inputs),
        bend=bend(inputs),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, replay())
