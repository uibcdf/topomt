"""Load the explicit development-only Rust clipping experiment."""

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
    """Use one Rust call per simplex or overlap polygon, only inside the pilot."""
    spec = spec_from_file_location('_dfn_clip', library.resolve(strict=True))
    if spec is None or spec.loader is None:
        raise ValueError('Expected a compiled Rust Python extension')
    extension = module_from_spec(spec)
    spec.loader.exec_module(extension)

    def skeletons(corners, cuts, spatial):
        planes = [[(*normal, offset) for normal, offset in group] for group in cuts]
        for vertices, edges in extension.clipped_skeletons(
            [_homogeneous(p) for p in corners], planes, spatial
        ):
            points = [_cartesian(v) for v in vertices]
            yield tuple(sorted(points)), [(points[a], points[b]) for a, b in edges]

    with patch.object(probe_regions, '_clipped_skeletons', skeletons):
        yield
