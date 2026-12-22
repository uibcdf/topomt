"""Compare lateral access throughout the same line on both lattice hulls."""

import argparse
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter
from typing import Literal

from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab import local_exit_reference as local
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.lattice_exposure import DISPLACED, REGULAR
from devtools.benchlab.local_exit_study import _receive
from devtools.benchlab.route_window_coverage import _certify_lateral, _profile
from devtools.benchlab.wall_rays import along, hull_distance
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.geometry import segment_is_free
from devtools.reference_validator.verify.polytope import _evaluate

PROTOCOL = local.ROOT / 'devguide/DFND/paired_lattice_route_coverage_protocol.md'
PROTOCOL_SHA = '4444d4efeaebd544603deacb1bc3a4000fa36beebc5290c9729d75878c3b529c'
_DIRECTIONS = {'+z': (0, 0, 1), '-z': (0, 0, -1), '+y': (0, 1, 0), '-y': (0, -1, 0)}


def _transverse_reference(study, station, normal, limits, row):
    directions = []
    for name, direction in _DIRECTIONS.items():
        end = along(station, direction, hull_distance(study.model, station, direction))
        if study.roles_at(study.access.scaled(end)) == {'lateral'} and segment_is_free(
            study.model, station, end
        ):
            if not directions:
                _certify_lateral(study, normal, limits, row, (station, end))
            directions.append(name)
    row['verified_direct_lateral_directions'] = directions


def _case(case, backend):
    probe = 0.4
    frozen = local.receipt(case)
    frozen_profile = next(
        p for p in frozen['profiles'] if p['probe_angstroms'] == probe
    )
    original = local.model_for(case, probe)
    topo, data, model = _receive(case, probe, backend, original)
    counts = catalog.inspect(topo, frozen, frozen_profile)
    if counts['regions'] != 1 or counts['openings'] != 49:
        raise ArithmeticError('The paired lattice lost its verified opening incidence')
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    planes = domain_planes(model)
    q = F(-11, 40)
    route = local._clip_segment((F(-2), q, q), (F(2), q, q), planes)
    if route is None:
        raise ArithmeticError('The declared transect misses the original hull')
    ends = [{p for p in planes if _evaluate(p, point) == 0} for point in route]
    profile = _profile(
        topo, parent, model, route, backend, 0, ends, _transverse_reference
    )
    return dict(profile, catalogue=counts, openings=data.dfn.region_graph['openings'])


def replay(backend: Literal['python', 'rust']) -> dict:
    """Replay both fixed 0.4 Å through-routes against the frozen incidence."""
    local._checked_bytes(PROTOCOL, PROTOCOL_SHA)
    cases = {}
    for case in (REGULAR, DISPLACED):
        start = perf_counter()
        cases[case] = _case(case, backend)
        print(
            case,
            len(cases[case]['intervals']),
            f'{perf_counter() - start:.2f}s',
            flush=True,
        )
    return dict(
        schema='topomt.benchlab.paired-lattice-route-coverage/1',
        protocol_sha256=PROTOCOL_SHA,
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a fresh output path')
    _write(args.output, replay(args.backend))
