"""Load the development-only Rust kernel for exact power-cell supports."""

from contextlib import contextmanager
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from math import gcd, lcm
from pathlib import Path
from unittest.mock import patch

from topomt.dfnd.core import probe_regions


def _homogeneous(p):
    if all(isinstance(x, int) for x in p):
        return (*p, 1)
    den = lcm(*(x.denominator for x in p))
    h = tuple(int(x * den) for x in p) + (den,)
    g = gcd(*h)
    return tuple(x // g for x in h)


def _cartesian(h):
    x, y, z, d = h
    return (x, y, z) if d == 1 else tuple(Fraction(n, d) for n in (x, y, z))


@contextmanager
def native_clipping(library: Path):
    """Use the selected native support kernel inside a benchmark context."""
    spec = spec_from_file_location('_dfn_clip', library.resolve(strict=True))
    if spec is None or spec.loader is None:
        raise ValueError('Expected a compiled Rust Python extension')
    extension = module_from_spec(spec)
    spec.loader.exec_module(extension)

    def partition(atlas, corners, owners, cuts, spatial):
        planes = [[(*normal, offset) for normal, offset in group] for group in cuts]
        sites = [(*atlas.xyz[i], atlas.weights[i]) for i in owners]
        vertices, indices, labels = extension.free_skeleton(
            [_homogeneous(p) for p in corners], planes, sites, spatial
        )
        points = [_cartesian(v) for v in vertices]
        cells = {
            owner: tuple(points[i] for i in ids)
            for owner, ids in zip(owners, indices, strict=True)
            if ids
        }
        return cells, {points[i]: points[witness] for i, witness in labels}

    def skeletons(corners, cuts, spatial):
        planes = [[(*normal, offset) for normal, offset in group] for group in cuts]
        for vertices, edges in extension.clipped_skeletons(
            [_homogeneous(p) for p in corners], planes, spatial
        ):
            points = [_cartesian(v) for v in vertices]
            yield tuple(sorted(points)), [(points[a], points[b]) for a, b in edges]

    # Keep the older clipping-only library usable for matched comparisons.
    target = (
        patch.object(probe_regions, '_free_skeleton', partition)
        if hasattr(extension, 'free_skeleton')
        else patch.object(probe_regions, '_clipped_skeletons', skeletons)
    )
    with target:
        yield
