"""Measure finite probe-center polylines and follow strict DFN incidence."""

from fractions import Fraction as F

from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.shape_study import locate
from devtools.benchlab.wall_rays import _compare_entry, along
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify._interval import _exact, _Interval, _sqrt
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    segment_is_free,
)
from topomt._ackredit import attributed
from topomt.dfnd._component_graph import _distances
from topomt.dfnd.core.probe_regions import height
from topomt.dfnd.data import DFNDData
from topomt.dfnd.mouth_profile import _crossing_kernel
from topomt.dfnd.region_graph import _probe_atlas


def _pair(v: _Interval) -> list[str]:
    if v.upper - v.lower > F(1, 10**12):
        raise ArithmeticError('Path measurement exceeds its width budget')
    return [str(v.lower), str(v.upper)]


def _points(path):
    return [list(map(str, p)) for p in path]


@attributed('geometry', route='benchlab', retain=False)
def measure(model: Model, positions: list[tuple]) -> dict:
    """Measure one candidate through a convex domain in the model frame (nm).

    Return the whole-segment decision, capacity, residual clearance, arc
    lengths, tied source atoms and dimensionless tortuosity. Rejected
    candidates retain diagnostics. Require distinct ends and nonzero steps.
    """
    path = list(map(point, positions))
    if len(path) < 2 or path[0] == path[-1] or not model.atoms:
        raise ValueError('A path requires distinct endpoints and obstacles')
    if any(not contains(model.domain, p) for p in path):
        raise ValueError('Position outside the declared support')
    arc = _exact(0)
    clear = []
    best = None
    limits: list[dict] = []
    for i, (a, b) in enumerate(zip(path, path[1:])):
        if a == b:
            raise ValueError('Repeated consecutive position')
        clear.append(segment_is_free(model, a, b))
        length = _sqrt(_squared(a, b), 192)
        axis = next(j for j in range(3) if a[j] != b[j])
        # The largest r - sqrt(d²) gives the smallest capacity. Compare
        # these algebraic numbers before rounding, even for unequal radii.
        ties: dict[F, list[int]] = {}
        for atom in model.atoms:
            q = _closest(atom.center, a, b)
            candidate = (atom.radius, _squared(q, atom.center))
            order = 1 if best is None else _compare_entry(candidate, best)
            if order > 0:
                best = candidate
                limits.clear()
                ties.clear()
            if order >= 0:
                t = (q[axis] - a[axis]) / (b[axis] - a[axis])
                ties.setdefault(t, []).append(atom.source_id)
        for t, atoms in sorted(ties.items()):
            limits.append(
                dict(
                    segment=i,
                    t=str(t),
                    atoms=sorted(atoms),
                    arc_nm=_pair(arc + length * _exact(t)),
                )
            )
        arc += length
    if best is None:
        raise ValueError('Missing limiting atom')
    radius, d2 = best
    if all(clear) != (d2 > (radius + model.probe) ** 2):
        raise ArithmeticError('Minimum capacity disagrees with reference segments')
    capacity = _sqrt(d2, 192) - _exact(radius)
    chord = _sqrt(_squared(path[0], path[-1]), 192)
    if chord.lower <= 0:
        raise ArithmeticError('Unresolved chord length')
    return dict(
        points_nm=_points(path),
        clear=all(clear),
        segments_clear=clear,
        capacity_nm=_pair(capacity),
        margin_nm=_pair(capacity - _exact(model.probe)),
        length_nm=_pair(arc),
        chord_nm=_pair(chord),
        tortuosity=_pair(arc / chord),
        limits=limits,
        atoms=sorted({a for hit in limits for a in hit['atoms']}),
    )


def _cuts(atlas, mesh, start, end):
    """Collect entry and exit parameters of every nonflat closed carrier."""
    result = {F(0), F(1)}
    a, b = [tuple(x * atlas.scale for x in p) for p in (start, end)]
    for row in mesh:
        planes = atlas.planes(tuple(map(int, row)))
        if not planes:
            continue
        lo, hi = F(0), F(1)
        for plane in planes.values():
            u, v = height(plane, a), height(plane, b)
            if u > 0 and v > 0:
                break
            if u > 0:
                lo = max(lo, u / (u - v))
            elif v > 0:
                hi = min(hi, u / (u - v))
        else:
            if lo <= hi:
                result.update((lo, hi))
    return sorted(result)


def _incidence(graph, position):
    """Require the local star at one passage point to be connected."""
    regions = set(position['region_ids'])
    patches = set(position['patch_ids'])
    links = []
    for pid in patches:
        incident = graph['patches'][pid]['region_ids']
        if not regions.issuperset(incident):
            raise ValueError('Patch ownership differs from the local incidence')
        links.append(set(incident))
    for seam in graph['seams']:
        if patches.issuperset(seam['patch_ids']):
            links.append(set(seam['region_ids']))
    reached = {min(regions)}
    while reached != regions:
        before = len(reached)
        for link in links:
            if reached & link:
                reached.update(link)
        if len(reached) == before or not reached <= regions:
            raise ValueError('Disconnected local passage incidence')


def _trace_segment(data, atlas, at, a, b, *, mesh=None):
    delta = tuple(y - x for x, y in zip(a, b, strict=True))
    cuts = _cuts(atlas, data.network.tetra_atoms if mesh is None else mesh, a, b)
    result = []
    for i, lo in enumerate(cuts):
        for hi in cuts[i : i + 2]:
            loc = at(along(a, delta, (lo + hi) / 2))
            result.append(
                dict(
                    t=[str(lo), str(hi)],
                    regions=loc['region_ids'],
                    patches=loc['patch_ids'],
                )
            )
    for i in range(1, len(result), 2):
        # A clear open span lies in the same convex carriers throughout.
        # Its connected free pieces must also contain both clear endpoints.
        for end in (result[i - 1], result[i + 1]):
            for key in ('regions', 'patches'):
                if not set(result[i][key]) <= set(end[key]):
                    raise ValueError('Passage lost an incident region or patch')
    return result


def _opening(graph, position):
    matches = [
        row['id']
        for row in graph['openings']
        if set(position['patch_ids']).intersection(row['patch_ids'])
    ]
    if len(matches) > 1:
        raise ValueError('Ambiguous opening membership')
    return matches[0] if matches else None


@attributed('dfnd', route='benchlab')
def trace(
    model: Model,
    data: DFNDData,
    positions: list[tuple],
    *,
    expected: list | None = None,
) -> dict:
    """Bind a clear path in nm to its ordered incident regions and patches.

    Keep point events and spans distinct. Coincident crossings at edges
    retain every incident node. Reject obstructed or mislabelled paths.
    """
    _check_model(data, model)
    metrics = measure(model, positions)
    if not metrics['clear']:
        raise ValueError('Obstructed polyline')
    graph = data.dfn.region_graph
    if graph is None:
        raise ValueError('A strict graph is required')
    atlas = _probe_atlas(data.network, data.dfn.query.probe_radius, 'python')
    path = list(map(point, positions))
    located = {}

    def at(p):
        if p not in located:
            location = locate(data, p)
            _incidence(graph, location)
            located[p] = location
        return located[p]

    segments = [_trace_segment(data, atlas, at, a, b) for a, b in zip(path, path[1:])]
    owners = {r['component_id'] for r in located.values()}
    if len(owners) != 1 or (expected is not None and segments != expected):
        raise ValueError('Path ownership or declared passage sequence differs')
    return dict(
        key=data.dfn.parameters['result_key'],
        model_sha256=model.digest,
        component=owners.pop(),
        metrics=metrics,
        segments=segments,
        openings=[_opening(graph, at(p)) for p in (path[0], path[-1])],
    )


def opening_chords(model: Model, data: DFNDData) -> list[dict]:
    """Try a straight route from the opening supports alone, with no landmarks."""
    _check_model(data, model)
    graph = data.dfn.region_graph
    if graph is None:
        raise ValueError('A strict graph is required')
    atoms = {atom.source_id: atom.center for atom in model.atoms}
    results = []
    for component in graph['components']:
        ids = component['opening_ids']
        if len(ids) != 2:
            continue
        ends = []
        for i in ids:
            patches = graph['openings'][i - 1]['patch_ids']
            corners = {k for j in patches for k in graph['patches'][j]['atom_indices']}
            ends.append(
                point(
                    [
                        sum(atoms[k][axis] for k in corners) / len(corners)
                        for axis in range(3)
                    ]
                )
            )
        record = dict(points_nm=_points(ends), openings=ids, component=component['id'])
        if ends[0] == ends[1]:
            record['status'] = 'coincident'
        elif not segment_is_free(model, *ends):
            record['status'] = 'obstructed'
        else:
            result = trace(model, data, ends)
            if result['openings'] != ids or result['component'] != component['id']:
                record['status'] = 'wrong_opening'
            else:
                record.update(status='accepted', trace=result)
        results.append(record)
    return results


def progress(adjacency: dict, left: set, right: set) -> tuple[int, dict]:
    """Return reversible relative progress using two interior hop distances."""
    a, b = _distances(adjacency, left), _distances(adjacency, right)
    d = min(a[i] for i in right)
    if not d:
        return 0, {}
    return d, {i: F(a[i] - b[i] + d, 2 * d) for i in adjacency}


def _witness(row):
    return point(list(map(F, row['witness_nm'])))


def _terminal(model, graph, oid):
    best = None
    for pid in sorted(graph['openings'][oid - 1]['patch_ids']):
        p = _witness(graph['patches'][pid])
        closest = None
        for atom in model.atoms:
            value = (atom.radius, _squared(p, atom.center))
            if closest is None or _compare_entry(value, closest) > 0:
                closest = value
        if best is None or _compare_entry(closest, best) < 0:
            selected = pid
            best = closest
    if best is None:
        raise ValueError('Missing boundary witnesses')
    return selected


def _station(group, coords):
    # Limit denominator growth in a trial point. All membership and
    # clearance decisions subsequently use the exact proposed coordinates.
    scale = 2**40
    return point(
        [
            F(round(sum(coords[i][k] for i in group) * scale / len(group)), scale)
            for k in range(3)
        ]
    )


def distance_trials(model: Model, graph: dict, component: dict) -> dict:
    """Propose and measure graph-guided polylines before incidence checks."""
    neighbors, boundary = _crossing_kernel(graph, component)
    left, right = component['opening_ids']
    d, u = progress(neighbors, set(boundary[left]), set(boundary[right]))
    if d == 0:
        return dict(separation=0, selected=None, trials={})
    pids = [_terminal(model, graph, oid) for oid in (left, right)]
    start, end = [_witness(graph['patches'][i]) for i in pids]
    coords = {i: _witness(graph['nodes'][i]) for i in u}
    trials: dict[str, dict] = {}
    selected = None
    for n in (1, 2, 4, 8):
        bands = [
            [i for i in sorted(u) if abs(n * u[i] - j) <= F(1, 2)] for j in range(1, n)
        ]
        if not all(bands):
            trials[str(n)] = dict(bands=bands, skip='empty_band')
            continue
        path = [start, *(_station(group, coords) for group in bands), end]
        if start == end or any(a == b for a, b in zip(path, path[1:])):
            trials[str(n)] = dict(bands=bands, skip='degenerate')
            continue
        metrics = measure(model, path)
        trials[str(n)] = dict(bands=bands, **metrics)
        if metrics['clear'] and (
            selected is None
            or F(metrics['capacity_nm'][0]) > F(trials[selected]['capacity_nm'][1])
        ):
            selected = str(n)
    return dict(separation=d, terminal_patches=pids, trials=trials, selected=selected)
