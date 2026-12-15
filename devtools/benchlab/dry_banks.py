"""Dry tetrahedron coverage, volume moments and wet boundary incidence."""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations

from devtools.benchlab.moment_bounds import PAIRS
from devtools.benchlab.opening_shape import _save
from devtools.benchlab.shape_bounds import describe
from devtools.reference_validator.verify._interval import (
    _exact,
    _Interval,
    _outward,
    _pi,
    _sqrt,
)
from devtools.reference_validator.verify.geometry import (
    _squared,
    cell_is_covered,
    split,
    volume,
)
from topomt._ackredit import attributed


def _moments(cells):
    moments = [F(0)] * 10
    for cell in cells:
        v = volume(cell)
        moments[0] += v
        sums = [sum(axis) for axis in zip(*cell.vertices, strict=True)]
        for i, value in enumerate(sums):
            moments[1 + i] += v * value / 4
        # Uniform tetrahedral barycentric weights have E[w_i*w_j]=(1+delta_ij)/20.
        for k, (i, j) in enumerate(PAIRS):
            products = sum(p[i] * p[j] for p in cell.vertices)
            moments[4 + k] += v * (sums[i] * sums[j] + products) / 20
    return moments


@attributed('geometry', route='benchlab', retain=False)
def _dimensions(cells, probe):
    if not cells or probe <= 0:
        raise ValueError('Expected positive support and probe radius')
    moments = _moments(cells)
    return dict(
        volume_nm3=str(moments[0]),
        moments=list(map(str, moments)),
        **_scales(tuple(map(_exact, moments)), probe),
    )


def _scales(moments, probe):
    shape = describe(moments)
    scale = _sqrt(F(12), 192) / _exact(2 * probe)
    sphere = _pi(60) * _exact(4 * probe**3 / 3)
    return dict(
        probe_volumes=_save(_outward(moments[0] / sphere, 128)),
        shape=shape,
        diameters=[
            _save(_outward(_Interval(*map(F, pair)) * scale, 128))
            for pair in shape['spread_nm']
        ],
    )


def _groups(atoms, probe, *, closed):
    """Components of expanded balls clipped to the convex hull of their centers."""
    neighbors: dict[int, set[int]] = {a.source_id: set() for a in atoms}
    for a, b in combinations(atoms, 2):
        overlap = (a.radius + b.radius + 2 * probe) ** 2 - _squared(a.center, b.center)
        if overlap > 0 or (closed and overlap == 0):
            neighbors[a.source_id].add(b.source_id)
            neighbors[b.source_id].add(a.source_id)
    pending = set(neighbors)
    result = []
    while pending:
        stack = [pending.pop()]
        members = []
        while stack:
            i = stack.pop()
            members.append(i)
            stack.extend(neighbors[i] & pending)
            pending.difference_update(neighbors[i])
        result.append(sorted(members))
    return sorted(result)


def _cover(model, cells, budget=50_000):
    # Repeated bisections share many vertices. Every atom can block any cell.
    @lru_cache(maxsize=8192)
    def blockers(p):
        return frozenset(
            a.source_id
            for a in model.atoms
            if _squared(p, a.center) <= (model.probe + a.radius) ** 2
        )

    def visit(cell, depth, tree):
        nonlocal budget
        if budget <= 0 or depth > 32:
            raise ArithmeticError('Dry coverage budget exhausted')
        budget -= 1
        common = frozenset.intersection(*map(blockers, cell.vertices))
        if common:
            tree.append(min(common))
            return
        tree.append(None)
        for child in split(cell):
            visit(child, depth + 1, tree)

    proofs = []
    for cell in cells:
        tree: list[int | None] = []
        visit(cell, 0, tree)
        proofs.append(tree)
    return proofs


def _verify(model, cells, proofs):
    # Reconstruct the pieces from the source tetrahedron, without the producer cache.
    if len(cells) != len(proofs) or sum(map(len, proofs)) > 50_000:
        raise ValueError('Invalid dry coverage count')
    for root, tree in zip(cells, proofs, strict=True):
        pending = [(root, 0)]
        for atom_id in tree:
            if not pending:
                raise ValueError('Extra coverage records')
            cell, depth = pending.pop()
            if atom_id is None and depth < 32:
                pending.extend((child, depth + 1) for child in reversed(split(cell)))
            elif type(atom_id) is not int or not cell_is_covered(model, cell, atom_id):
                raise ValueError('Invalid coverage witness')
        if pending:
            raise ValueError('Incomplete coverage tree')


def _supports(data):
    """Rebuild face adjacency for a single strict wet parent from source triples."""
    graph = data.dfn.region_graph
    (wet,) = data.dfn.components.wet
    banks = data.dfn.components.dry
    wet_ids = set(wet.node_indices)
    keys = {}
    neighbors = defaultdict(list)
    dry_ids = set()
    for cell in graph['cells']:
        i = cell['tetrahedron_id']
        keys[i] = tuple(sorted(cell['atom_indices']))
        if bool(cell['region_ids']) != (i in wet_ids):
            raise ValueError('Mismatched wet carrier')
        if cell['rule'] != 'flat' and i not in wet_ids:
            dry_ids.add(i)
        for face in combinations(keys[i], 3):
            neighbors[face].append(i)

    owners = {}
    expected_edges = set()
    supports = {}
    for bank in banks:
        name = bank.component_id
        ids = bank.node_indices
        for i in ids:
            if i in owners:
                raise ValueError('Multiple dry owners')
            owners[i] = name
        supports[name] = sorted(keys[i] for i in ids)
        if supports[name] != sorted(map(tuple, bank.tetrahedron_support)):
            raise ValueError('Changed dry support')
        for link in bank.raw_record['dry_edges']:
            a, b = link['source_tetrahedron_id'], link['target_tetrahedron_id']
            expected_edges.add(tuple(sorted((a, b))))
    if owners.keys() != dry_ids:
        raise ValueError('Missing or spurious dry tetrahedron')

    adjacency = defaultdict(set)
    boundary = defaultdict(list)
    permeable = {tuple(sorted(p['atom_indices'])) for p in graph['patches']}
    for face, nodes in neighbors.items():
        if len(nodes) not in (1, 2):
            raise ValueError('Nonmanifold carrier face')
        if all(i in dry_ids for i in nodes) and len(nodes) == 2:
            a, b = nodes
            if face in permeable or owners[a] != owners[b]:
                raise ValueError('Inconsistent dry adjacency')
            adjacency[a].add(b)
            adjacency[b].add(a)
            expected_edges.remove(tuple(sorted(nodes)))
        elif len(wet_ids.intersection(nodes)) == 1 and face not in permeable:
            other = set(nodes) - wet_ids
            key = owners.get(other.pop(), 'flat') if other else 'hull'
            boundary[key].append(list(face))
    if expected_edges or sum(map(len, boundary.values())) != wet.n_wall_faces:
        raise ValueError('Inconsistent boundary or dry edges')
    for bank in banks:
        pending = [bank.node_indices[0]]
        seen = set()
        while pending:
            i = pending.pop()
            if i not in seen:
                seen.add(i)
                pending.extend(adjacency[i] - seen)
        if seen != set(bank.node_indices):
            raise ValueError('Disconnected dry support')
    return supports, {k: sorted(v) for k, v in boundary.items()}
