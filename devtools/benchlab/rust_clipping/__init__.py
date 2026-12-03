"""Load the development-only Rust kernel for exact power-cell supports."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack, contextmanager
from functools import cached_property
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from typing import Any
from unittest.mock import patch
from weakref import WeakKeyDictionary

from topomt.dfnd.core import probe_regions
from topomt.dfnd.core._homogeneous import cartesian as _cartesian
from topomt.dfnd.core._homogeneous import homogeneous as _homogeneous


class _AtomicSupport(probe_regions.PowerSupport):
    """Export only the witnesses used by the graph until inspection is requested."""

    def __init__(self, native):
        self.native = native
        self.pieces = tuple(_cartesian(p) for p in native.witnesses())

    def locate(self, point):
        return _cartesian(self.native.locate(_homogeneous(point)))

    @cached_property
    def _geometry(self):
        owners, (vertices, indices, labels) = self.native.geometry()
        return _decode(owners, vertices, indices, labels)

    @property
    def cells(self):
        return self._geometry[0]

    @property
    def labels(self):
        return self._geometry[1]


def _decode(owners, vertices, indices, labels):
    points = [_cartesian(v) for v in vertices]
    cells = {
        owner: tuple(points[i] for i in ids)
        for owner, ids in zip(owners, indices, strict=True)
        if ids
    }
    return cells, {points[i]: points[witness] for i, witness in labels}


def _load_extension(library):
    spec = spec_from_file_location('_dfn_clip', library.resolve(strict=True))
    if spec is None or spec.loader is None:
        raise ValueError('Expected a compiled Rust Python extension')
    extension = module_from_spec(spec)
    spec.loader.exec_module(extension)
    return extension


@contextmanager
def native_clipping(library: Path, *, workers: int = 1):
    """Use a native kernel and optionally share supports within successive frames.

    This development context temporarily selects process-wide DFND operators.
    The caller supplies the admitted worker count. The pool lives for the context.
    """
    if not isinstance(workers, int) or isinstance(workers, bool) or workers < 1:
        raise ValueError('Expected a positive integer number of workers')
    extension = _load_extension(library)

    def partition(atlas, corners, owners, cuts, spatial):
        planes = [[(*normal, offset) for normal, offset in group] for group in cuts]
        sites = [(*atlas.xyz[i], atlas.weights[i]) for i in owners]
        vertices, indices, labels = extension.free_skeleton(
            [_homogeneous(p) for p in corners], planes, sites, spatial
        )
        return _decode(owners, vertices, indices, labels)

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
    with ExitStack() as stack:
        stack.enter_context(target)
        if not hasattr(extension, 'AtomFrame'):
            if workers > 1:
                raise ValueError(
                    'Shared workers require the native atomic support kernel'
                )
            yield None
            return

        frames: WeakKeyDictionary[probe_regions.ProbeAtlas, Any] = WeakKeyDictionary()
        original = probe_regions.ProbeAtlas._build

        def frame_for(atlas):
            if atlas not in frames:
                atoms = [(*p, w) for p, w in zip(atlas.xyz, atlas.weights, strict=True)]
                frames[atlas] = extension.AtomFrame(atoms, atlas.sites)
            return frames[atlas]

        if hasattr(extension.AtomFrame, 'lower_power_sites'):

            def lower_power_sites(atlas, point, vertex):
                return frame_for(atlas).lower_power_sites(_homogeneous(point), vertex)

            stack.enter_context(
                patch.object(
                    probe_regions.ProbeAtlas, '_lower_power_sites', lower_power_sites
                )
            )

        def build_batch(atlas, keys, pool=None):
            result, pending = {}, []
            for key in keys:
                if len(key) in (2, 3) and atlas._boundary_covered(key):
                    result[key] = probe_regions.PowerSupport(atlas, (), {}, False)
                else:
                    pending.append(key)
            if not pending:
                return result
            frame = frame_for(atlas)
            batches = [pending[i : i + 8] for i in range(0, len(pending), 8)]
            groups = (
                map(frame.build, batches)
                if pool is None
                else pool.map(frame.build, batches)
            )
            for batch, supports in zip(batches, groups, strict=True):
                result.update(
                    (key, _AtomicSupport(s))
                    for key, s in zip(batch, supports, strict=True)
                )
            return result

        def build(atlas, ids):
            if len(ids) not in (2, 3, 4):
                return original(atlas, ids)
            return build_batch(atlas, (ids,))[ids]

        stack.enter_context(patch.object(probe_regions.ProbeAtlas, '_build', build))
        if workers > 1:
            from devtools.benchlab.dfn_frame_workers import shared_partitions
            from topomt.dfnd import region_graph

            pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))

            def partitions(atlas, rows):
                return shared_partitions(
                    atlas, rows, build_batch=build_batch, pool=pool
                )

            stack.enter_context(
                patch.object(region_graph, '_cell_partitions', partitions)
            )
        yield build_batch
