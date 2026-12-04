"""Adapt the optional compiled kernel to the strict DFND support model."""

from functools import cached_property
from importlib import import_module
from numbers import Integral
from types import ModuleType

from ._homogeneous import cartesian, homogeneous
from .probe_regions import PowerSupport, ProbeAtlas

_COMPANION = 'topomt_dfnd_rust'
_EXTENSION = f'{_COMPANION}._dfn_clip'


def _load_installed_extension() -> ModuleType | None:
    try:
        extension = import_module(_EXTENSION)
    except ModuleNotFoundError as exc:
        if exc.name in (_COMPANION, _EXTENSION):
            return None
        raise
    if getattr(extension, 'ABI_VERSION', None) != 1:
        raise ImportError('Incompatible topomt-dfnd-rust extension ABI. Install ABI 1.')
    return extension


def available_dfnd_backends() -> tuple[str, ...]:
    """Return the available exact clipping backends for strict DFND.

    Returns
    -------
    tuple of str
        ``('python',)`` or ``('python', 'rust')`` when the companion is present.

    Raises
    ------
    ImportError
        The installed Rust companion failed to load or has an incompatible ABI.

    Examples
    --------
    >>> from topomt.dfnd import available_dfnd_backends
    >>> 'python' in available_dfnd_backends()
    True
    """
    return ('python', 'rust') if _load_installed_extension() else ('python',)


def _worker_count(workers: int) -> int:
    if isinstance(workers, bool) or not isinstance(workers, Integral) or workers < 1:
        raise ValueError('workers must be a positive integer')
    return int(workers)


class _AtomicSupport(PowerSupport):
    """Expose exact witnesses immediately and decode geometry only for inspection."""

    def __init__(self, native):
        self.native = native
        self.pieces = tuple(cartesian(p) for p in native.witnesses())

    def locate(self, point):
        return cartesian(self.native.locate(homogeneous(point)))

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
    points = [cartesian(v) for v in vertices]
    cells = {
        owner: tuple(points[i] for i in ids)
        for owner, ids in zip(owners, indices, strict=True)
        if ids
    }
    return cells, {points[i]: points[witness] for i, witness in labels}


def _clip_free_skeleton(extension, atlas, corners, owners, cuts, spatial):
    planes = [[(*normal, offset) for normal, offset in group] for group in cuts]
    sites = [(*atlas.xyz[i], atlas.weights[i]) for i in owners]
    vertices, indices, labels = extension.free_skeleton(
        [homogeneous(p) for p in corners], planes, sites, spatial
    )
    return _decode(owners, vertices, indices, labels)


def _new_atom_frame(extension, atlas):
    atoms = [(*point, w) for point, w in zip(atlas.xyz, atlas.weights, strict=True)]
    return extension.AtomFrame(atoms, atlas.sites)


def _build_atomic_supports(atlas, frame_for, keys, pool=None):
    result, pending = {}, []
    for key in keys:
        if len(key) in (2, 3) and atlas._boundary_covered(key):
            result[key] = PowerSupport(atlas, (), {}, False)
        else:
            pending.append(key)
    if pending:
        frame = frame_for()
        batches = [pending[i : i + 8] for i in range(0, len(pending), 8)]
        groups = (
            map(frame.build, batches)
            if pool is None
            else pool.map(frame.build, batches)
        )
        for batch, supports in zip(batches, groups, strict=True):
            result.update(
                (key, _AtomicSupport(s)) for key, s in zip(batch, supports, strict=True)
            )
    return result


class _NativeProbeAtlas(ProbeAtlas):
    """Own the Rust frame, with all other strict DFND behavior inherited."""

    def __init__(self, coordinates, radii, probe):
        self._extension = _load_installed_extension()
        if self._extension is None:
            raise ImportError(
                'backend="rust" requires an installed topomt-dfnd-rust wheel'
            )
        super().__init__(coordinates, radii, probe)

    @cached_property
    def _native_frame(self):
        return _new_atom_frame(self._extension, self)

    def _clip_free_skeleton(self, corners, owners, cuts, spatial):
        return _clip_free_skeleton(
            self._extension, self, corners, owners, cuts, spatial
        )

    def _lower_power_sites(self, point, vertex):
        return self._native_frame.lower_power_sites(homogeneous(point), vertex)

    def _build_batch(self, keys, pool=None):
        return _build_atomic_supports(self, lambda: self._native_frame, keys, pool)

    def _build(self, ids):
        if len(ids) not in (2, 3, 4):
            return super()._build(ids)
        return self._build_batch((ids,))[ids]
