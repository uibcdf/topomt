"""Run the predeclared automatic two-opening path experiment."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from time import process_time

from devtools.benchlab import centering_study as study
from devtools.benchlab import corridor_path as route
from devtools.benchlab import opening_points as search
from devtools.benchlab import throat_volumes as tube
from devtools.benchlab import transverse_center as center
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.wall_rays import _compare_entry
from topomt._ackredit import attributed

PROTOCOL = 'b6ef7fa8ed84383cd48715d51a326c308a8d82ada0aef25da92522bdd9a0a1bd'


def _graph(model, data, source):
    key = data.dfn.parameters['result_key']
    if model.digest != source['model_sha256'] or key != source['key']:
        raise ValueError('Different atomic input or strict graph')
    return dict(
        key=key,
        model_sha256=model.digest,
        probe_nm=str(model.probe),
        mouths=search.openings(model, data),
    )


def straight(controls: dict) -> dict:
    """Compare automatic choices to the known square centers after selection."""
    result = {}
    for name, states in controls.items():
        meshes = {}
        for factory in (tube.parent, tube.ref):
            model = factory.fixture(name)
            sites = str(len(model.atoms))
            data = tube.native_data(model, backend='python')
            source = states['start']['meshes'][sites]
            row = _graph(model, data, source)
            ends = []
            for mouth in row['mouths']:
                (candidate,) = mouth['candidates']
                ends.append(search.position(candidate))
            row['metrics'] = route.measure(model, ends)
            if (
                sorted(ends) != [(F(-3, 4), 0, 0), (F(3, 4), 0, 0)]
                or not row['metrics']['clear']
            ):
                raise ArithmeticError('Missed the square axis')
            meshes[sites] = row
        result[name] = meshes
    return result


def _attached(row):
    return row['triangles'] == [True, True] and row['metrics']['clear']


def accept(row: dict, incumbent: dict) -> bool:
    """Require a clear endpoint displacement and strict whole-path gain."""
    return _attached(row) and F(row['metrics']['capacity_nm'][0]) > F(
        incumbent['capacity_nm'][1]
    )


def _attach(model, seed, a, b):
    path = [a, *seed[1:-1], b]
    return dict(
        triangles=[
            center.triangle_is_free(model, seed[i], path[i], seed[j])
            for i, j in ((0, 1), (-1, -2))
        ],
        metrics=route.measure(model, path),
    )


def _select(model, mouths, original):
    left, right = (m['candidates'] for m in mouths)
    seed = study._path(original)
    selected, best = 'original', original
    trials = {}
    for i, j in product(range(len(left)), range(len(right))):
        t = process_time()
        key = f'{i}-{j}'
        trial = _attach(
            model, seed, search.position(left[i]), search.position(right[j])
        )
        trials[key] = trial
        if not _attached(trial):
            continue
        if accept(trial, best):
            selected, best = key, trial['metrics']
        # An initially inferior attachment may give the best refined route.
        update = study.refine(model, trial['metrics'], segments=16, span=1)
        trial['refinement'] = update
        if study.improves(update, best):
            selected, best = key + '-refined', update['metrics']
        print(f'{key} {process_time() - t:.3f} s CPU, selected {selected}', flush=True)
    return dict(trials=trials, selected=selected, original=original, metrics=best)


def _bound(model, mouths, best):
    bounds = [search._key(m['upper']) for m in mouths]
    weak = 0 if _compare_entry(*bounds) >= 0 else 1
    mouth = mouths[weak]
    upper = mouth['upper']
    result = dict(opening=mouth['opening'], upper=upper)
    if F(best['capacity_nm'][1]) < F(upper['limit_nm'][0]):
        return result
    # Overlapping enclosures alone would not prove equality.
    path = study._path(best)[:: 1 if weak == 0 else -1]
    (endpoint,) = [
        p for p in mouth['candidates'] if p['attains'] and search.position(p) == path[0]
    ]
    proof = study.check(model, path, (path[0], path[-1]), endpoint['ties'][0])
    if (F(proof['atom_radius_nm']), F(proof['center_distance_nm2'])) != bounds[weak]:
        raise ArithmeticError('Endpoint and opening bounds disagree')
    return dict(result, endpoint_proof=proof)


def _bend(radius, source):
    catalog = study.catalog
    receipt = catalog.read_reference(study.CASE)
    (profile,) = [
        p for p in receipt['profiles'] if float(p['probe_angstroms']) == radius
    ]
    model = study.catalog_hull_model(catalog.PDBS[study.CASE], receipt, profile)
    data = getattr(catalog.run(study.CASE, radius, backend='python'), 'dfnd')
    result = _graph(model, data, source)
    mouths = result['mouths']
    if radius == 3.0:
        if mouths or source['distance_routes']:
            raise ArithmeticError('Unexpected high-probe proposal')
        return result
    graph = data.dfn.region_graph
    (component,) = [c for c in graph['components'] if len(c['opening_ids']) == 2]
    proposal = route.distance_trials(model, graph, component)
    (control,) = source['distance_routes']
    if proposal['selected'] != '8' or proposal['trials'] != control['trials']:
        raise ValueError('Changed automatic distance proposal')
    original = {k: v for k, v in proposal['trials']['8'].items() if k != 'bands'}
    result.update(_select(model, mouths, original))
    best = result['metrics']
    passage = study.parent._both_ways(model, data, study._path(best))
    if (
        passage['component'] != component['id']
        or passage['openings'] != component['opening_ids']
    ):
        raise ArithmeticError('Changed component or openings')
    return dict(result, passage=passage, bound=_bound(model, mouths, best))


@attributed('dfnd', route='benchlab')
def replay() -> dict:
    """Recompute both square controls and the two bend profiles from atoms."""
    if (
        sha256((tube.CASE / 'opening_points_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Different protocol')
    source = study.sources()
    return dict(
        schema='topomt.benchlab.opening_points/1',
        length_unit='nm',
        protocol_sha256=PROTOCOL,
        parent_sha256=study.PARENT,
        straight=straight(source['straight']),
        bend=_bend(1.4, source['bent']['1.4']),
        closed=_bend(3.0, source['bent']['3.0']),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, replay())
