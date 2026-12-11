"""Choose a separating probe using only finite groups and terminal faces."""

from collections.abc import Callable
from math import isfinite

from devtools.benchlab import adaptive_throat as first
from devtools.benchlab import closure_refinement as second
from devtools.benchlab.closing_connections import UnresolvedSweep
from topomt.dfnd._component_graph import _incidence, _partition


def observe(graph: dict) -> list:
    """Describe each connected group by wet IDs and its openings' hull triangles."""
    faces = {
        p['id']: tuple(sorted(p['atom_indices']))
        for p in graph['patches']
        if p['on_hull']
    }
    openings = {
        o['id']: sorted({faces[p] for p in o['patch_ids']}) for o in graph['openings']
    }
    return [
        (sorted(c['region_ids']), sorted(openings[o] for o in c['opening_ids']))
        for c in graph['components']
    ]


def _encode(groups, index, ends):
    # The frozen selector takes sets of integers. Use nonnegative face
    # indices to identify terminals and negative query-local region tokens
    # to represent interior membership, including completely sealed groups.
    result = []
    seen: set[int] = set()
    for ids, supports in groups:
        if (
            not ids
            or min(ids) < 0
            or len(set(ids)) != len(ids)
            or seen.intersection(ids)
        ):
            raise UnresolvedSweep('Invalid finite partition')
        seen.update(ids)
        try:
            mouths = [sorted({index[f] for f in opening}) for opening in supports]
        except KeyError as error:
            raise UnresolvedSweep('A new terminal face appeared') from error
        tokens = [-i - 1 for i in ids] + [j for m in mouths for j in m]
        result.append((tokens, mouths))
    status = first.state(result, ends)
    if status in ('ambiguous', 'extra_component') or (
        status == 'joined' and len(groups) != 1
    ):
        raise UnresolvedSweep('Unknown terminal owner or extra component')
    return status, result


def scan(start: float, query: Callable[[float], list]) -> dict:
    """Run the two frozen search stages in nm on a fixed mesh with disjoint terminals."""
    if not isfinite(start) or start <= 0:
        raise ValueError('Expected a finite positive starting radius in nm')
    original = query(start)
    if len(original) != 1 or len(original[0][1]) != 2:
        raise UnresolvedSweep('Need a connected group with two openings')
    a, b = map(set, original[0][1])
    if not a or not b or a & b:
        raise UnresolvedSweep('The initial openings must occupy disjoint triangles')
    index = {f: i for i, f in enumerate(sorted(a | b))}
    ends = [{index[f] for f in support} for support in (a, b)]
    samples = []
    encoded = {}

    def visit(r):
        groups = original if r == start else query(r)
        sample = dict(probe_nm=r, groups=groups, status='unresolved')
        samples.append(sample)
        status, encoded[r] = _encode(groups, index, ends)
        sample['status'] = status
        return status

    def observe_extra(r):
        visit(r)
        return encoded[r]

    initial = first.choose(start, visit)
    result = dict(
        first=initial,
        second=None,
        samples=samples,
        status='unresolved',
        bounds=initial['bounds'],
        selected=None,
    )
    if initial['status'] not in ('mouth_loss', 'separate'):
        return result
    lo, hi = initial['bounds']
    extra = second.refine(ends, (lo, hi), encoded[lo], encoded[hi], observe_extra)
    result.update(
        second=dict(status=extra['status'], count=len(extra['samples'])),
        bounds=extra['bounds'],
        selected=initial['selected'] or extra['selected'],
        status=initial['status'] if extra['status'] == 'preserved' else extra['status'],
    )
    return result


def passage(
    adjacency: dict, terminals: list[set[int]], removed: set[int], cut: list
) -> bool:
    """Check all paths between surviving terminal supports after a virtual cut."""
    if len(terminals) != 2 or any(
        not support or support & removed for support in terminals
    ):
        raise UnresolvedSweep('Interior cut touches an original terminal')
    edges = {i: set(v) for i, v in adjacency.items()}
    for i, j, _ in cut:
        edges[i].remove(j)
        edges[j].remove(i)
    groups = _partition(edges, set(edges) - removed)
    return any(all(s.intersection(group) for s in terminals) for group in groups)


def cuts(graph: dict, transfer: dict) -> dict:
    """Retain alternative paths and test whether each part of the proposed cut matters."""
    (component,) = graph['components']
    adjacency, _, ends = _incidence(graph, component)
    terminals = list(ends.values())
    removed = {n['id'] for n in transfer['nodes'] if n['status'] != 'unique'}
    links = transfer['links']['direct']
    return dict(
        original=passage(adjacency, terminals, set(), []),
        after_cut=passage(adjacency, terminals, removed, links),
        after_one_removal={
            str(i): passage(adjacency, terminals, {i}, []) for i in sorted(removed)
        },
        after_restoring_one={
            str(i): passage(adjacency, terminals, removed - {i}, links)
            for i in sorted(removed)
        },
        after_restoring_link=[
            passage(adjacency, terminals, removed, links[:i] + links[i + 1 :])
            for i in range(len(links))
        ],
    )
