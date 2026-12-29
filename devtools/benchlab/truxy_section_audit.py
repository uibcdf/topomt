"""Audit exact clipped power cells on subsets of existing BenchLab inputs.

Both ordinary and regular neighbors propose halfspaces. Only exact all-site
comparisons on the provisional vertices decide whether a constraint is missing.
The experiment never supplies a DFN or a public Topography result.
"""

import argparse
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace

import numpy as np
from scipy.spatial import Delaunay  # type: ignore[import-untyped]

from devtools.benchlab import staggered_window, trux_receiving
from devtools.benchlab.rust_clipping import _load_extension
from topomt.dfnd.core._homogeneous import cartesian, power_numerator
from topomt.dfnd.core._native_clipping import _NativeProbeAtlas
from topomt.dfnd.core.probe_regions import dot, sub
from topomt.dfnd.core.section_partition import _cells, _hull, solid_clip

CLIPPER = 'bd106459736d2601d744467c0a737f5cb74729bab27a69870ebac8300757e1fc'


def _prefix(atlas, owner, limit=16):
    """Use a closed ball to extract a prefix of the exhaustive stable order."""
    center = atlas.xyz[owner]
    radius = atlas._bin_width
    lower = tuple(x - radius for x in center)
    upper = tuple(x + radius for x in center)
    nearby = []
    for other in atlas._box_sites(lower, upper):
        if other != owner:
            delta = sub(atlas.xyz[other], center)
            d2 = dot(delta, delta)
            if d2 <= radius**2:
                nearby.append((d2, atlas.site_order[other], other))
    return [i for _, _, i in sorted(nearby)[:limit]]


def _certify(atlas, hull, owner, seeds):
    center = atlas.xyz[owner]

    def order(i):
        delta = sub(atlas.xyz[i], center)
        return dot(delta, delta), atlas.site_order[i]

    def clip(faces, indices):
        for other in sorted(indices, key=order):
            faces = solid_clip(faces, atlas.bisector(owner, other))
            if not faces:
                break
        return faces

    initial = set(_prefix(atlas, owner) if seeds is None else seeds)
    faces = clip(hull, initial)
    # Power differences are affine. A constraint missing everywhere on
    # this superset cannot become necessary after further intersection.
    vertices = {p for face in faces for p in face}
    added = set()
    start = perf_counter()
    for point in vertices:
        added.update(atlas._lower_power_sites(cartesian(point), owner))
    lookup = perf_counter() - start
    if initial & added or owner in added:
        raise ArithmeticError('A retained site violates a provisional vertex')
    if added:
        # A true prefix lets us resume in the original clipping order.
        faces = clip(faces, added) if seeds is None else clip(hull, initial | added)
    if not any(
        power_numerator(p, center, atlas.weights[owner]) > 0
        for face in faces
        for p in face
    ):
        faces = ()
    return faces, dict(
        seeds=len(initial),
        vertices=len(vertices),
        added=len(added),
        repaired=int(bool(added)),
        lookup_s=lookup,
    )


def _canonical(faces):
    # Compare whole oriented rings, allowing only cyclic rotation and
    # permutation of faces. Count literal ordering differences separately.
    return sorted(min(ring[k:] + ring[:k] for k in range(len(ring))) for ring in faces)


def _trial(atlas, hull, selected, hints, expected):
    start = perf_counter()
    result = {}
    stats: Counter[str] = Counter()
    lookup = 0.0
    for i in selected:
        faces, row = _certify(atlas, hull, i, None if hints is None else hints[i])
        lookup += row.pop('lookup_s')
        stats.update(row)
        if faces:
            result[i] = faces
    elapsed = perf_counter() - start
    if result.keys() != expected.keys() or any(
        _canonical(result[i]) != _canonical(expected[i]) for i in expected
    ):
        raise ArithmeticError('Different surviving sites or oriented cell geometry')
    if hints is None and result != expected:
        raise ArithmeticError('The ordered prefix changed an exact ring')
    return dict(
        **stats,
        lookup_s=lookup,
        cells_s=elapsed,
        order_differences=sum(result[i] != expected[i] for i in expected),
    )


def _input(name):
    if name in ('5cna', 'separated_gates'):
        x, r, ids, digest = trux_receiving.prepare(name, None)
        return x, r, ids, 0.14, digest
    model = staggered_window.arms()[0][name]
    x = np.array([a.center for a in model.atoms], dtype=float)
    r = np.array([a.radius for a in model.atoms], dtype=float)
    return x, r, np.arange(len(r)), float(model.probe), model.digest


def _study(trx, extension, name):
    x, r, ids, probe, digest = _input(name)
    mesh = Delaunay(x)
    atlas = _NativeProbeAtlas(x, r, probe, extension)
    if len(atlas.sites) != len(r):
        raise ValueError('The selected controls require distinct centers')
    if name == '5cna':
        # First occurrence of each radius and six coordinate extrema.
        selected = sorted(
            set(
                map(
                    int,
                    np.concatenate(
                        [np.unique(r, return_index=True)[1], x.argmin(0), x.argmax(0)]
                    ),
                )
            )
        )
    else:
        selected = list(atlas.sites)
    start = perf_counter()
    _, hull = _hull(SimpleNamespace(tetra_atoms=mesh.simplices), atlas)
    hull_s = perf_counter() - start
    start = perf_counter()
    expected = dict(_cells(atlas, hull, sites=selected))
    full_s = perf_counter() - start
    start = perf_counter()
    _ = atlas._native_frame
    frame_s = perf_counter() - start
    start = perf_counter()
    offsets, adjacent = mesh.vertex_neighbor_vertices
    ordinary = {
        i: set(map(int, adjacent[offsets[i] : offsets[i + 1]])) for i in selected
    }
    ordinary_s = perf_counter() - start
    seeds = {'ordinary': ordinary, 'prefix': None}
    info = dict(
        case=name,
        model_sha256=digest,
        sites=len(r),
        probe_nm=probe,
        selected=[int(ids[i]) for i in selected],
        active=len(expected),
        rings_sha256=sha256(json.dumps(expected).encode()).hexdigest(),
        hull_s=hull_s,
        frame_s=frame_s,
        ordinary_seed_s=ordinary_s,
        full_s=full_s,
    )
    start = perf_counter()
    exact = [(F(radius) + F(probe)) ** 2 for radius in r]
    weights = np.array(exact, dtype=float)
    info['rounded_weights'] = sum(
        a != F(b) for a, b in zip(exact, weights, strict=True)
    )
    info['weights_s'] = perf_counter() - start
    start = perf_counter()
    try:
        regular = trx.triangulate(
            x, weights=weights, outputs={'edges', 'hidden'}, threads=1
        )
    except trx.GeometryError as exc:
        info['regular_refusal'] = exc.code
    else:
        info['regular_mesh_s'] = perf_counter() - start
        info['hidden'] = len(regular.hidden)
        start = perf_counter()
        neighbors: dict[int, set[int]] = {i: set() for i in selected}
        # Even a hidden or missing site gets checked from the entire hull.
        for a, b in regular.edges.vertices.tolist():
            if a in neighbors:
                neighbors[a].add(b)
            if b in neighbors:
                neighbors[b].add(a)
        info['regular_seed_s'] = perf_counter() - start
        seeds['regular'] = neighbors
    info['pairs'] = [
        {key: _trial(atlas, hull, selected, seeds[key], expected) for key in order}
        for order in (list(seeds), list(reversed(seeds)))
    ]
    return info


def _main():
    import truxy as trx  # type: ignore[import-untyped]

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('clipper', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if sha256(args.clipper.read_bytes()).hexdigest() != CLIPPER or args.output.exists():
        parser.error('Use the archived receiver and a new output')
    provider = trux_receiving.provenance(trx)
    for path in ('module', 'checkout'):
        del provider[path]
    extension = _load_extension(args.clipper)
    cases = [
        _study(trx, extension, name)
        for name in ('separated_gates', 'contracting', 'reopening', '5cna')
    ]
    evidence = dict(
        schema='topomt.section-hints/1',
        clipper=CLIPPER,
        provider=provider,
        driver=sha256(Path(__file__).read_bytes()).hexdigest(),
        cases=cases,
    )
    with args.output.open('x') as f:
        json.dump(evidence, f, indent=2)
        f.write('\n')


if __name__ == '__main__':
    _main()
