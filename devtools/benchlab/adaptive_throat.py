"""Select a second probe by the first loss of communication between two mouths."""

from collections.abc import Callable
from math import isfinite

from devtools.benchlab.branch_attachment import _carriers
from devtools.benchlab.closing_connections import UnresolvedSweep
from devtools.benchlab.moving_throat import transfer
from devtools.benchlab.two_offset_events import WIDTH, _bisect
from topomt import pyunitwizard as puw
from topomt.dfnd.mouth_profile import _crossing_kernel


def state(groups: list, ends: list[set[int]]) -> str:
    """Track descendants by containment in the two open mouth supports."""
    owners = {}
    for i, (members, mouths) in enumerate(groups):
        for support in mouths:
            matches = [j for j, end in enumerate(ends) if set(support) <= end]
            if (
                not support
                or not set(support) <= set(members)
                or len(matches) != 1
                or matches[0] in owners
            ):
                return 'ambiguous'
            owners[matches[0]] = i
    if len(owners) != 2:
        return 'mouth_loss'
    if owners[0] == owners[1]:
        return 'joined'
    return 'separate' if len(groups) == 2 else 'extra_component'


def choose(start: float, observe: Callable[[float], str]) -> dict:
    """Bracket communication loss using only a graph-state query."""
    if not isfinite(start) or start <= 0:
        raise ValueError('The open radius must be finite and positive')
    states = {}

    def sample(radius):
        status = observe(radius)
        states[radius] = status
        if status not in ('joined', 'separate', 'mouth_loss', 'extra_component'):
            raise UnresolvedSweep('Unresolved carrier or opening identity')
        return {'joined'} if status == 'joined' else set()

    try:
        if not sample(start):
            return dict(status='invalid_start', bounds=None, selected=None)
        lo = start
        for _ in range(4):
            hi = 2 * lo
            if not isfinite(hi):
                raise ValueError('The trial radius exceeds the finite range')
            if not sample(hi):
                break
            lo = hi
        else:
            return dict(status='censored', bounds=[lo, None], selected=None)
        lo, hi = _bisect({'joined': [lo, hi]}, sample)['joined']
        if not 0 < hi - lo <= WIDTH:
            raise UnresolvedSweep('Incomplete communication bracket')
    except UnresolvedSweep:
        return dict(status='ambiguous', bounds=None, selected=None)
    return dict(
        status=states[hi],
        bounds=[lo, hi],
        selected=hi if states[hi] == 'separate' else None,
    )


def _groups(graph, index):
    try:
        carrier = {v: index[tuple(sorted(ids))] for v, ids in _carriers(graph).items()}
    except (ValueError, KeyError) as error:
        raise UnresolvedSweep('Missing or split wet carrier') from error
    groups = []
    for c in graph['components']:
        _, boundaries = _crossing_kernel(graph, c)
        mouths = sorted(
            sorted(carrier[v] for v in support) for support in boundaries.values()
        )
        groups.append((sorted(carrier[v] for v in c['region_ids']), mouths))
    return groups


def search(base) -> tuple[dict, dict]:
    """Query the fixed mesh, retaining the observations for independent checks."""
    initial = base.dfn.region_graph
    if (
        initial is None
        or len(initial['components']) != 1
        or len(initial['openings']) != 2
    ):
        raise UnresolvedSweep('Expected one connected two-mouth component')
    (component,) = initial['components']
    try:
        first = _carriers(initial)
    except ValueError as error:
        raise UnresolvedSweep('Split initial carrier') from error
    order = sorted(tuple(sorted(ids)) for ids in first.values())
    index = {ids: i for i, ids in enumerate(order)}
    initial_groups = _groups(initial, index)
    (a, b) = map(set, initial_groups[0][1])
    if a & b:
        raise UnresolvedSweep('Overlapping terminal supports')
    start = base.dfn.query.probe_radius
    cache = {}
    samples = {}

    def observe(radius):
        data = (
            base
            if radius == start
            else base.at_probe(puw.quantity(radius, 'nm'), backend='python', workers=1)
        )
        if data.network is not base.network or data.dfn.query.probe_radius != radius:
            raise ValueError('Expected the requested radius on the initial mesh')
        graph = data.dfn.region_graph
        if graph is None:
            raise ValueError('Missing strict DFN')
        cache[radius] = data
        groups = _groups(graph, index)
        status = state(groups, [a, b])
        samples[radius] = dict(
            status=status, groups=groups, result_key=data.dfn.parameters['result_key']
        )
        return status

    result = choose(start, observe)
    selected = result['selected']
    if selected is not None:
        pieces = [
            (set(nodes), set(mouths[0]))
            for nodes, mouths in samples[selected]['groups']
        ]
        sides = transfer(set(index.values()), [a, b], pieces)
        edges, _ = _crossing_kernel(initial, component)
        ids = {v: index[tuple(sorted(atoms))] for v, atoms in first.items()}
        cross, lost = [], []
        for v, row in edges.items():
            for u, n in row.items():
                i, j = ids[v], ids[u]
                if i in sides['a'] and j in sides['b']:
                    cross.append([i, j, n])
                if i < j and (i in sides['tie'] or j in sides['tie']):
                    lost.append([i, j, n])
        result.update(
            sides=sides, crossings=sorted(cross), incident_on_losses=sorted(lost)
        )
    result.update(
        carriers=order, samples=[dict(probe_nm=r, **s) for r, s in samples.items()]
    )
    return result, cache
