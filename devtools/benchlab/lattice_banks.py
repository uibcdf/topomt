"""Relate fully dry carriers to the four measured lattice geometries."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.dry_banks import (
    _cover,
    _dimensions,
    _groups,
    _moments,
    _scales,
    _supports,
    _verify,
)
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.lattice_exposure import DISPLACED, ORIGIN, REGULAR, receive
from devtools.benchlab.local_exit_reference import STUDIES, model_for
from devtools.benchlab.local_moments import _load, _store
from devtools.benchlab.opening_shape import _save
from devtools.reference_validator.model import Tetrahedron, _determinant
from devtools.reference_validator.verify._interval import _exact
from devtools.reference_validator.verify.geometry import _squared, volume
from devtools.reference_validator.verify.polytope import _cross, _result
from topomt._ackredit import attributed

FOLDER = STUDIES / DISPLACED
PROTOCOL = sha256((FOLDER / 'dry_protocol.md').read_bytes()).hexdigest()
ARCHIVE = FOLDER / 'dry_banks_v1.json.gz'
INPUTS = {
    (REGULAR, 0.4): 'bb191ba2c81f9f164a72041994bfcf2964b76b6ce3948c5bd9855e0f0855fc28',
    (
        DISPLACED,
        0.4,
    ): 'f9a2f1ed99e66265729d66c949ccd4711d75dee02f8354ed1fecc04c6294616b',
    (REGULAR, 1.4): 'b008ca09bc9772cbb68fe90937cb65d60fd84c2167e028fec2df87c53844c63c',
    (
        DISPLACED,
        1.4,
    ): '90acf7bb548b22af7930a73c80b8b72a995b3791ecc4d5fbc2ee4ee1fa6a7479',
}


def _rank(ids, nominal):
    p, *others = [nominal[i] for i in ids]
    edges = [tuple(b - a for a, b in zip(p, q, strict=True)) for q in others]
    if _determinant(*edges):
        return 3
    return 2 if any(any(_cross(edges[0], e)) for e in edges[1:]) else 1


def _excluded(model, full_cells, free):
    hull = model.domain
    facets = _result(hull.vertices, hull.planes)['facets']
    # ORIGIN is checked strictly interior by the paired opening study.
    pieces = []
    for facet in facets:
        a, *others = [hull.vertices[i] for i in facet['vertex_indices']]
        for i in range(len(others) - 1):
            pieces.append(Tetrahedron((ORIGIN, a, others[i], others[i + 1])))
    whole = _moments(pieces)
    if whole[0] != volume(hull) or whole != _moments(full_cells):
        raise ArithmeticError('Hull and mesh moments disagree')
    return tuple(_exact(v) - u for v, u in zip(whole, free, strict=True))


def _profile(case, radius, backend):
    digest = INPUTS[case, radius]
    stem = 'perfect' if case == REGULAR else 'jittered'
    prior = _read(
        FOLDER / f'lattice_{stem}_{round(10 * radius):02d}_v1.json.gz', digest
    )
    model, data, source = receive(case, radius, backend)
    if prior['source'] != source:
        raise ValueError('Original opening ownership changed')
    coords = {a.source_id: a.center for a in model.atoms}
    nominal = {a.source_id: a.center for a in model_for(REGULAR, 0.4).atoms}
    # The same source ID must denote the same grid site across the pair.
    if coords.keys() != nominal.keys() or any(
        _squared(p, nominal[i]) >= F('0.175') ** 2 for i, p in coords.items()
    ):
        raise ValueError('A site moved by at least half a grid pitch')
    supports, boundary = _supports(data)
    mesh = set()
    full_cells = []
    for cell in data.dfn.region_graph['cells']:
        ids = tuple(sorted(cell['atom_indices']))
        if ids in mesh or (_rank(ids, coords) < 3) != (cell['rule'] == 'flat'):
            raise ValueError('Repeated carrier or invalid dimension')
        if cell['rule'] != 'flat':
            full_cells.append(Tetrahedron(tuple(coords[i] for i in ids)))
        mesh.add(ids)
    cells = {
        name: [Tetrahedron(tuple(coords[i] for i in ids)) for ids in support]
        for name, support in supports.items()
    }
    ordered = [cell for key in sorted(cells) for cell in cells[key]]
    proofs = _cover(model, ordered)
    _verify(model, ordered, proofs)
    banks = {}
    for name, support in supports.items():
        banks[name] = dict(
            atoms=[list(ids) for ids in support],
            nominal_rank=[_rank(ids, nominal) for ids in support],
            **_dimensions(cells[name], model.probe),
        )
    dry = sum((F(b['volume_nm3']) for b in banks.values()), F())
    free = _load(prior['moments'])
    obstacle = _excluded(model, full_cells, free)
    excluded = obstacle[0]
    if dry > excluded.lower or excluded.lower <= 0:
        raise ArithmeticError('Dry support exceeds excluded volume')
    row = dict(
        input_sha256=digest,
        model=model.digest,
        probe_A=radius,
        parent=source['parent'],
        openings=len(source['openings']),
        wall_faces=source['carrier_faces'],
        boundary=boundary,
        banks=banks,
        coverage=proofs,
        dry_nm3=str(dry),
        free_nm3=_save(free[0]),
        excluded_nm3=_save(excluded),
        obstacle=dict(
            closed_groups=_groups(model.atoms, model.probe, closed=True),
            strict_groups=_groups(model.atoms, model.probe, closed=False),
            moments=_store(obstacle),
            **_scales(obstacle, model.probe),
        ),
        direct_nm3=source['direct_nm3'],
        dry_share=_save(_exact(dry) / excluded),
    )
    return mesh, row


def _compare(case, backend):
    first, small = _profile(case, 0.4, backend)
    second, large = _profile(case, 1.4, backend)
    if first != second:
        raise ValueError('Changed mesh in the radius sweep')
    owners = {tuple(t): k for k, b in large['banks'].items() for t in b['atoms']}
    for bank in small['banks'].values():
        targets = {owners.get(tuple(t)) for t in bank['atoms']}
        if len(targets) != 1 or None in targets:
            raise ValueError('Lost or split a fully dry component')
        bank['at_large_probe'] = targets.pop()
    return [small, large]


@attributed('dfnd', route='benchlab')
def measure() -> dict:
    """Replay both lattices and certify every fully dry tetrahedron.

    Returns
    -------
    dict
        Four source-bound queries, exact dry moments, shape intervals,
        ordered coverage trees, wet boundary contacts and bank continuity.

    Raises
    ------
    ValueError, ArithmeticError
        Input, coverage, numerical or identity checks failed.
    """
    return dict(
        protocol=PROTOCOL,
        cases={case: _compare(case, 'python') for case in (REGULAR, DISPLACED)},
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, measure())
