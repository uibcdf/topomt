"""Independently verify clipped power cells and exhaustive free-region gluing.

Completeness uses the documented convex-cap/polytope-skeleton lemma, not a
sampled graph heuristic. Producer clipping and graph search are never imported.
"""

from collections.abc import Callable, Iterable
from fractions import Fraction
from itertools import combinations
from math import comb, gcd
from typing import Any, Optional

from ..hull_model import HullLimits
from ..model import (
    Atom,
    Model,
    _record,
    decode_point,
    encode_point,
    encode_scalar,
    point,
    record_digest,
)
from ..power_contracts import PowerLimits, bounding_planes, domain_planes
from .geometry import _squared, contains, point_is_free, segment_is_free, volume
from .polytope import (
    _cross,
    _dot,
    _evaluate,
    _integer_coordinates,
    _vertices,
)


def _power_forms(model: Model) -> dict[int, tuple[tuple[int, ...], int]]:
    """Scale the linear coefficients and negated constant of each power."""
    return {
        atom.source_id: _integer_coordinates(
            (
                *(-2 * x for x in atom.center),
                (atom.radius + model.probe) ** 2 - _dot(atom.center, atom.center),
            )
        )
        for atom in model.atoms
    }


def _planes(
    model: Model,
    atom: Optional[Atom],
    *,
    forms: Optional[dict[int, tuple[tuple[int, ...], int]]] = None,
) -> tuple[tuple[int, int, int, int], ...]:
    """Independently expand each q_i-q_j affine polynomial."""
    planes = set(domain_planes(model)) | set(bounding_planes(model))
    if atom is not None:
        if forms is None:
            forms = _power_forms(model)
        own, da = forms[atom.source_id]
        for other in model.atoms:
            if other.center == atom.center:
                continue
            theirs, db = forms[other.source_id]
            x, y, z, rhs = (a * db - b * da for a, b in zip(own, theirs, strict=True))
            divisor = gcd(x, y, z, rhs)
            planes.add((x // divisor, y // divisor, z // divisor, rhs // divisor))
    return tuple(sorted(planes))


def _indices(raw: object, size: int) -> list[int]:
    if (
        not isinstance(raw, list)
        or any(type(v) is not int or not 0 <= v < size for v in raw)
        or raw != sorted(set(raw))
    ):
        raise ValueError('Noncanonical power-cell index list')
    return raw


def _pairs(raw: object, size: int) -> list[tuple[int, int]]:
    if not isinstance(raw, list):
        raise ValueError('Power-cell edges must be arrays')
    result = []
    for pair in raw:
        if (
            not isinstance(pair, list)
            or len(pair) != 2
            or any(type(i) is not int for i in pair)
            or not 0 <= pair[0] < pair[1] < size
        ):
            raise ValueError('Invalid power-cell edge')
        result.append((pair[0], pair[1]))
    if result != sorted(set(result)):
        raise ValueError('Duplicated or unsorted cell edges')
    return result


def _geometric_edges(
    vertices: list[tuple[tuple[int, ...], int]],
    planes: tuple[tuple[int, int, int, int], ...],
) -> list[tuple[int, int]]:
    """Enumerate plane-pair lines, independently of producer vertex-pair ranks."""
    on = [
        {i for i, (v, d) in enumerate(vertices) if _dot(p, v) == p[3] * d}
        for p in planes
    ]
    edges = set()
    for a, b in combinations(range(len(planes)), 2):
        if not any(_cross(planes[a][:3], planes[b][:3])):
            continue
        shared = sorted(on[a] & on[b])
        if len(shared) > 2:
            raise ValueError('Verified convex cell has non-extreme collinear vertices')
        if len(shared) == 2:
            edges.add((shared[0], shared[1]))
    return sorted(edges)


def _parts(nodes: list[int], edges: list[tuple[int, int]]) -> list[list[int]]:
    parent = {i: i for i in nodes}

    def root(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a, b in edges:
        ra, rb = root(a), root(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)
    groups: dict[int, list[int]] = {}
    for i in nodes:
        groups.setdefault(root(i), []).append(i)
    return sorted(groups.values(), key=lambda g: g[0])


def _partition(raw: object, expected: list[list[int]], size: int) -> None:
    if not isinstance(raw, list):
        raise ValueError('Component partition must be an array')
    for group in raw:
        if not _indices(group, size):
            raise ValueError('Empty proposed component')
    if raw != expected:
        raise ValueError('Component partition differs from complete checked incidence')


def _edge_clear(
    start: tuple[tuple[int, ...], int],
    end: tuple[tuple[int, ...], int],
    balls: Iterable[tuple[tuple[int, ...], int]],
) -> bool:
    """Check every ball on a segment already admitted to the convex domain."""
    (x, y, z), da = start
    (bx, by, bz), db = end
    ax, ay, az = x * db, y * db, z * db
    dx, dy, dz = bx * da - ax, by * da - ay, bz * da - az
    length2 = dx * dx + dy * dy + dz * dz
    scale = da * db
    for (cx, cy, cz, r), dc in balls:
        # Displacement to the atom in units of 1/(da db dc). The
        # segment direction still uses 1/(da db), so dc cancels
        # from the strict interior distance comparison.
        u, v, w = cx * scale - ax * dc, cy * scale - ay * dc, cz * scale - az * dc
        power = u * u + v * v + w * w - (r * scale) ** 2
        if power <= 0:
            return False
        projection = u * dx + v * dy + w * dz
        if projection <= 0:  # Also covers zero length.
            continue
        if projection >= length2 * dc:
            if power + (length2 * dc - 2 * projection) * dc <= 0:
                return False
        elif power * length2 <= projection**2:
            return False
    return True


def _power_numerator(
    x: int, y: int, z: int, denominator: int, ball: tuple[tuple[int, ...], int]
) -> int:
    (cx, cy, cz, radius), scale = ball
    dx, dy, dz = (
        x * scale - cx * denominator,
        y * scale - cy * denominator,
        z * scale - cz * denominator,
    )
    r = radius * denominator
    return dx * dx + dy * dy + dz * dz - r * r


def _checked_free_vertices(
    vertices: list[tuple[tuple[int, ...], int]],
    planes: tuple[tuple[int, int, int, int], ...],
    owner: Optional[int],
    expanded_balls: dict[int, tuple[tuple[int, ...], int]],
) -> list[int]:
    """Check all halfspaces and independently compare quadratic powers."""
    free = []
    for index, ((x, y, z), denominator) in enumerate(vertices):
        if any(a * x + b * y + c * z > d * denominator for a, b, c, d in planes):
            raise ValueError('Supporting subset enlarges the true source power cell')
        if owner is None:
            free.append(index)
            continue
        ball = expanded_balls[owner]
        own = _power_numerator(x, y, z, denominator, ball)
        own_scale_squared = ball[1] ** 2
        # The vertex denominator squared is common to both powers. The
        # remaining factors are positive, so cross multiplication keeps ties.
        if any(
            own * other[1] ** 2
            > _power_numerator(x, y, z, denominator, other) * own_scale_squared
            for source_id, other in expanded_balls.items()
            if source_id != owner
        ):
            raise ValueError('A source power ordering is false')
        # The checked owner minimizes power over all expanded source balls.
        if own > 0:
            free.append(index)
    return free


def checked_cells(
    model: Model,
    rows: object,
    *,
    limits: PowerLimits = PowerLimits(),
    complete: bool = True,
    offset: int = 0,
    stop_check: Optional[Callable[[], None]] = None,
) -> list[dict[str, Any]]:
    """Reconstruct a complete inventory or an explicitly incomplete prefix.

    Parameters
    ----------
    model : Model
        Frozen all-atom model.
    rows : object
        Complete inventory or an explicitly incomplete consecutive slice.
    limits : PowerLimits
        Finite checking envelope.
    complete : bool
        Require the entire inventory when true.
    offset : int
        First source owner of a local slice.
    stop_check : callable or None
        Cooperative stop callback.

    Returns
    -------
    list of dict
        Independently reconstructed local cells; slices supply no global count.

    Raises
    ------
    ValueError
        Invalid model, proof, work envelope or saved state.
    """
    if len(model.atoms) > limits.max_atoms:
        raise ValueError('Power-cell atom budget exceeded')
    sorted_atoms = sorted(model.atoms, key=lambda a: a.source_id)
    owners: list[Optional[Atom]] = list(sorted_atoms)
    if not owners:
        owners.append(None)
    if (
        type(offset) is not int
        or not 0 <= offset < len(owners)
        or (complete and offset)
    ):
        raise ValueError('Invalid local source-cell offset')
    owners = owners[offset:]
    if not isinstance(rows, list) or (
        len(rows) != len(owners) if complete else len(rows) > len(owners)
    ):
        raise ValueError('Complete source-cell inventory differs')
    expanded_balls = {
        a.source_id: _integer_coordinates((*a.center, a.radius + model.probe))
        for a in sorted_atoms
    }
    cells = []
    forms = _power_forms(model)
    box = set(bounding_planes(model))
    total_vertices = total_edges = steps = 0
    for atom, row in zip(owners, rows):
        if stop_check is not None:
            stop_check()
        if (
            not isinstance(row, dict)
            or (atom is not None and type(row.get('atom_id')) is not int)
            or row.get('atom_id') != (None if atom is None else atom.source_id)
        ):
            raise ValueError('Power-cell source identity or order differs')
        if 'coincident_dominator' in row:
            _record(row, {'atom_id', 'coincident_dominator'})
            source_id = row['coincident_dominator']
            other = next(
                (
                    a
                    for a in model.atoms
                    if type(source_id) is int and a.source_id == source_id
                ),
                None,
            )
            if (
                atom is None
                or other is None
                or other.center != atom.center
                or other.radius <= atom.radius
            ):
                raise ValueError('Coincident-cell infeasibility is false')
            cells.append(
                {
                    'atom_id': row['atom_id'],
                    'vertices': (),
                    'free_vertices': [],
                    'free_edges': [],
                }
            )
            continue
        _record(
            row,
            {'atom_id', 'support', 'vertices', 'edges', 'free_vertices', 'free_edges'},
        )
        if atom is not None and any(
            a.center == atom.center and a.radius > atom.radius for a in model.atoms
        ):
            raise ValueError(
                'A strictly dominated coincident cell needs its infeasibility witness'
            )
        planes = _planes(model, atom, forms=forms)
        steps += len(planes)
        if steps > limits.max_clip_steps:
            raise ValueError('Power-cell constraint budget exceeded')
        ids = _indices(row['support'], len(planes))
        if not 6 <= len(ids) <= limits.max_support_planes:
            raise ValueError('Power-cell support budget exceeded')
        kept = tuple(planes[i] for i in ids)
        if not box <= set(kept):
            raise ValueError('Cell boundedness enclosure is omitted')
        vertices = _vertices(
            kept,
            HullLimits(
                max_facets=limits.max_support_planes,
                max_plane_triples=comb(limits.max_support_planes, 3),
            ),
            stop_check=stop_check,
        )
        if (
            not isinstance(row['vertices'], list)
            or tuple(decode_point(v) for v in row['vertices']) != vertices
        ):
            raise ValueError('Complete power-cell vertex inventory differs')
        scaled = [_integer_coordinates(v) for v in vertices]
        free = _checked_free_vertices(
            scaled, planes, None if atom is None else atom.source_id, expanded_balls
        )
        edges = _geometric_edges(scaled, kept)
        if _pairs(row['edges'], len(vertices)) != edges:
            raise ValueError('Complete geometric edge inventory differs')
        if _indices(row['free_vertices'], len(vertices)) != free:
            raise ValueError('Free vertex inventory differs from all atoms')
        available = set(free)
        free_edges = [
            (i, j)
            for i, j in edges
            if i in available
            and j in available
            and _edge_clear(scaled[i], scaled[j], expanded_balls.values())
        ]
        if _pairs(row['free_edges'], len(vertices)) != free_edges:
            raise ValueError('Free whole-edge inventory differs')
        total_vertices += len(vertices)
        total_edges += len(edges)
        if (
            len(vertices) > limits.max_vertices_per_cell
            or total_vertices > limits.max_total_vertices
            or total_edges > limits.max_edges
        ):
            raise ValueError('Power-cell vertex/edge work budget exceeded')
        cells.append(
            {
                'atom_id': row['atom_id'],
                'vertices': vertices,
                'free_vertices': free,
                'free_edges': free_edges,
                'support_planes': kept if free else (),
            }
        )
    return cells


def check(
    model: Model, certificate: object, *, limits: PowerLimits = PowerLimits()
) -> dict[str, Any]:
    """Check complete all-atom cells, edges, free regions and boundary incidences."""
    result, _ = _check_with_geometry(model, certificate, limits=limits)
    return result


def _check_with_geometry(
    model: Model, certificate: object, *, limits: PowerLimits = PowerLimits()
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Return fresh geometry only after checking the entire partition."""
    cert = _record(
        certificate,
        {
            'schema',
            'kind',
            'model_sha256',
            'arithmetic',
            'construction',
            'cells',
            'nodes',
            'components',
            'boundary_components',
        },
    )
    if (
        cert['schema'] != 'topomt.reference-validator.certificate/1'
        or cert['kind'] != 'power_cell_topology'
        or cert['arithmetic'] != 'rational-exact/1'
        or cert['model_sha256'] != model.digest
        or cert['construction'] != 'power-skeleton-caps/1'
    ):
        raise ValueError('Power-cell proof convention or model binding differs')
    cells = checked_cells(model, cert['cells'], limits=limits)
    points = sorted(
        {cell['vertices'][i] for cell in cells for i in cell['free_vertices']}
    )
    if (
        not isinstance(cert['nodes'], list)
        or [decode_point(v) for v in cert['nodes']] != points
    ):
        raise ValueError('Complete glued free-vertex inventory differs')
    node_id = {v: i for i, v in enumerate(points)}
    edges = sorted(
        {
            (node_id[cell['vertices'][i]], node_id[cell['vertices'][j]])
            for cell in cells
            for i, j in cell['free_edges']
        }
    )
    groups = _parts(list(range(len(points))), edges)
    _partition(cert['components'], groups, len(points))
    boundary = domain_planes(model)
    faces = [
        {i for i, p in enumerate(boundary) if _dot(p, v) == p[3] * d}
        for v, d in map(_integer_coordinates, points)
    ]
    patches = _parts(
        [i for i, f in enumerate(faces) if f],
        [(a, b) for a, b in edges if faces[a] & faces[b]],
    )
    _partition(cert['boundary_components'], patches, len(points))
    region_of = {v: i for i, g in enumerate(groups) for v in g}
    boundary_patches = []
    for index, nodes in enumerate(patches):
        incidence = {region_of[i] for i in nodes}
        if len(incidence) != 1:
            raise ValueError('Boundary patch has inconsistent region incidence')
        node_set = set(nodes)
        supports = []
        for cell in cells:
            by_face: dict[int, list[int]] = {}
            for i in cell['free_vertices']:
                node = node_id[cell['vertices'][i]]
                if node in node_set:
                    for face_index in faces[node]:
                        by_face.setdefault(face_index, []).append(i)
            for face_index, local in sorted(by_face.items()):
                supports.append(
                    {
                        'atom_id': cell['atom_id'],
                        'domain_plane_index': face_index,
                        'local_free_vertex_ids': local,
                    }
                )
        boundary_patches.append(
            {
                'patch_id': f'PATCH-{index + 1}',
                'region_id': f'REG-{next(iter(incidence)) + 1}',
                'node_ids': nodes,
                'face_supports': supports,
            }
        )
    regions = []
    for index, nodes in enumerate(groups):
        supports = []
        for cell in cells:
            local = [
                i
                for i in cell['free_vertices']
                if region_of[node_id[cell['vertices'][i]]] == index
            ]
            if local:
                supports.append(
                    {'atom_id': cell['atom_id'], 'local_free_vertex_ids': local}
                )
        attached = [
            p['patch_id']
            for p in boundary_patches
            if p['region_id'] == f'REG-{index + 1}'
        ]
        regions.append(
            {
                'region_id': f'REG-{index + 1}',
                'node_ids': nodes,
                'representative': encode_point(points[nodes[0]]),
                'cell_supports': supports,
                'boundary_patch_ids': attached,
                'touches_domain_boundary': bool(attached),
            }
        )
    return {
        'topology_complete': True,
        'topology_status': 'resolved',
        'n_components': len(groups),
        'regions': regions,
        'n_boundary_patches': len(patches),
        'boundary_status': 'resolved',
        'boundary_patches': boundary_patches,
        'length_unit': 'nm',
        'nodes': cert['nodes'],
        'edges': [list(e) for e in edges],
        'support_meaning': 'Strict free subsets of source power cells (or their declared domain faces) classified by their supporting-root vertex component; never entire convex cells or faces.',
        'per_region_volume_status': 'not_computed',
        'volume_lower': encode_scalar(Fraction()),
        'volume_upper': encode_scalar(volume(model.domain) if groups else Fraction()),
        'volume_unit': 'nm**3',
        'volume_enclosure_status': 'resolved',
        'precision_status': 'not_requested',
        'construction': 'power-skeleton-caps/1',
        'power_limits': limits.to_record(),
    }, cells


def _locate(
    model: Model,
    cert: dict[str, Any],
    checked: dict[str, Any],
    x: tuple[Fraction, Fraction, Fraction],
) -> dict[str, Any]:
    state = (
        'outside_domain'
        if not contains(model.domain, x)
        else 'free'
        if point_is_free(model, x)
        else 'blocked'
    )
    result: dict[str, Any] = {
        'model_sha256': model.digest,
        'topology_certificate_sha256': record_digest(cert),
        'point': encode_point(x),
        'length_unit': 'nm',
        'point_state': state,
        'region_id': None,
        'boundary_patch_id': None,
    }
    if state != 'free':
        return result
    atom = (
        min(
            model.atoms,
            key=lambda a: (
                _squared(x, a.center) - (a.radius + model.probe) ** 2,
                a.source_id,
            ),
        )
        if model.atoms
        else None
    )
    cell = next(
        c
        for c in cert['cells']
        if c['atom_id'] == (None if atom is None else atom.source_id)
    )
    vertices = [decode_point(v) for v in cell['vertices']]
    center = point((0, 0, 0)) if atom is None else atom.center

    def root(
        candidates: list[tuple[Fraction, Fraction, Fraction]],
    ) -> tuple[Fraction, Fraction, Fraction]:
        v = max(
            candidates,
            key=lambda v: sum((a - b) * (c - b) for a, b, c in zip(x, center, v)),
        )
        if not segment_is_free(model, x, v):
            raise ValueError('Supporting-root segment is not free')
        return v

    v = root(vertices)
    node = checked['nodes'].index(encode_point(v))
    result['region_id'] = next(
        r['region_id'] for r in checked['regions'] if node in r['node_ids']
    )
    result['root_point'] = encode_point(v)
    for plane in domain_planes(model):
        if _evaluate(plane, x) == 0:
            face_root = root([q for q in vertices if _evaluate(plane, q) == 0])
            face_node = checked['nodes'].index(encode_point(face_root))
            result['boundary_patch_id'] = next(
                p['patch_id']
                for p in checked['boundary_patches']
                if face_node in p['node_ids']
            )
            break
    return result


def locate(
    model: Model, certificate: object, x: tuple[Fraction, Fraction, Fraction]
) -> dict[str, Any]:
    """Assign a point to a complete checked physical region and boundary patch.

    Parameters
    ----------
    model : Model
        All-atom model, fixed probe and bounded convex observation domain.
    certificate : object
        Complete power-cell certificate; independently checked before use.
    x : tuple of Fraction
        Exact probe-center coordinates in nm.

    Returns
    -------
    dict
        Occupancy, model-scoped region and optional boundary-patch identity.
        A free point includes its exactly checked supporting-root endpoint.

    Raises
    ------
    ValueError
        The certificate, coordinates or geometric support are invalid.
    """
    from . import verify

    checked = verify(model, certificate)
    if (
        not isinstance(certificate, dict)
        or certificate['kind'] != 'power_cell_topology'
    ):
        raise ValueError('Region location requires a complete power-cell certificate')
    return _locate(model, certificate, checked, point(x))


def path_between(
    model: Model,
    certificate: object,
    start: tuple[Fraction, Fraction, Fraction],
    end: tuple[Fraction, Fraction, Fraction],
) -> dict[str, Any]:
    """Prove anchor separation or return a separately checkable continuous path.

    Parameters
    ----------
    model : Model
        All-atom model, fixed probe and bounded convex observation domain.
    certificate : object
        Complete power-cell certificate; independently checked before use.
    start, end : tuple of Fraction
        Exact free probe-center anchors in nm.

    Returns
    -------
    dict
        Input bindings and resolved connectivity. Separated anchors identify
        different complete regions. Connected anchors include a continuous
        piecewise-linear path independently checked against every source atom.

    Raises
    ------
    ValueError
        A certificate is invalid or either anchor is blocked/outside the domain.
    """
    from . import verify

    checked = verify(model, certificate)
    if (
        not isinstance(certificate, dict)
        or certificate['kind'] != 'power_cell_topology'
    ):
        raise ValueError('Connectivity requires a complete power-cell certificate')
    return _path_between_checked(model, certificate, checked, start, end)


def _path_between_checked(
    model: Model,
    certificate: dict[str, Any],
    checked: dict[str, Any],
    start: tuple[Fraction, Fraction, Fraction],
    end: tuple[Fraction, Fraction, Fraction],
) -> dict[str, Any]:
    from . import verify

    start, end = point(start), point(end)
    a, b = (_locate(model, certificate, checked, x) for x in [start, end])
    if a['point_state'] != 'free' or b['point_state'] != 'free':
        raise ValueError(
            'Connectivity anchors must both be free in the declared domain'
        )
    common = {
        'connectivity_status': 'resolved',
        'model_sha256': model.digest,
        'topology_certificate_sha256': record_digest(certificate),
        'start': encode_point(start),
        'end': encode_point(end),
        'length_unit': 'nm',
        'start_membership': a,
        'end_membership': b,
    }
    if a['region_id'] != b['region_id']:
        return {
            **common,
            'connected': False,
            'start_region_id': a['region_id'],
            'end_region_id': b['region_id'],
        }
    first, last = (checked['nodes'].index(q['root_point']) for q in [a, b])
    neighbors: dict[int, list[int]] = {i: [] for i in range(len(checked['nodes']))}
    for i, j in checked['edges']:
        neighbors[i].append(j)
        neighbors[j].append(i)
    parent: dict[int, Optional[int]] = {first: None}
    todo = [first]
    while todo and last not in parent:
        v = todo.pop(0)
        for w in neighbors[v]:
            if w not in parent:
                parent[w] = v
                todo.append(w)
    chain = []
    cursor: Optional[int] = last
    while cursor is not None:
        chain.append(cursor)
        cursor = parent[cursor]
    points = [
        encode_point(start),
        *[checked['nodes'][i] for i in reversed(chain)],
        encode_point(end),
    ]
    proof = {
        'schema': 'topomt.reference-validator.certificate/1',
        'kind': 'path',
        'model_sha256': model.digest,
        'arithmetic': 'rational-exact/1',
        'points': points,
    }
    verify(model, proof)
    return {
        **common,
        'connected': True,
        'region_id': a['region_id'],
        'path_certificate': proof,
    }


def query_anchors(
    model: Model,
    certificate: object,
    *,
    anchors: dict[str, tuple[Fraction, Fraction, Fraction]],
    pairs: list[tuple[str, str]],
) -> dict[str, Any]:
    """Check one detached topology proof and answer a bounded batch of queries.

    Parameters
    ----------
    model : Model
        Immutable all-atom fixed-probe model and declared convex domain.
    certificate : object
        Complete power-cell certificate, detached and independently checked
        once for this batch. No unchecked caller-supplied result is accepted.
    anchors : dict
        At most 32 named exact probe-center positions in nm.
    pairs : list of tuple of str
        At most 32 pairs of existing anchor names; both positions must be free.

    Returns
    -------
    dict
        Detached points, checked region/patch memberships and resolved pair
        answers. Each returned continuous path is independently checked against
        every source ball. No verification state is cached across calls.

    Raises
    ------
    ValueError
        The proof, named inputs, work budget or connection anchors are invalid.
    """
    from .context import CheckedTopology

    return CheckedTopology(model, certificate).query_anchors(
        anchors=anchors, pairs=pairs
    )


def _query_checked(
    model: Model,
    detached: dict[str, Any],
    checked: dict[str, Any],
    *,
    anchors: dict[str, tuple[Fraction, Fraction, Fraction]],
    pairs: list[tuple[str, str]],
) -> dict[str, Any]:
    """Private continuation; callers supply detached genuinely checked state."""

    if (
        not isinstance(anchors, dict)
        or len(anchors) > 32
        or any(not isinstance(k, str) or not k for k in anchors)
        or not isinstance(pairs, list)
        or len(pairs) > 32
    ):
        raise ValueError('Invalid anchor batch or work budget')
    points = {name: point(x) for name, x in anchors.items()}
    connections = []
    for pair in pairs:
        if (
            not isinstance(pair, (tuple, list))
            or len(pair) != 2
            or any(not isinstance(k, str) or k not in points for k in pair)
        ):
            raise ValueError('A connection needs two existing named anchors')
        connections.append((pair[0], pair[1]))
    locations = {
        name: _locate(model, detached, checked, x) for name, x in points.items()
    }
    return {
        'length_unit': 'nm',
        'model_sha256': model.digest,
        'topology_certificate_sha256': record_digest(detached),
        'points': {name: encode_point(x) for name, x in points.items()},
        'locations': locations,
        'pairs': [
            _path_between_checked(model, detached, checked, points[a], points[b])
            for a, b in connections
        ],
    }
