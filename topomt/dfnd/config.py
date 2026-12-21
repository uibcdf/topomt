"""Typed immutable configuration objects for DFND."""

from dataclasses import asdict, dataclass, replace
from typing import Any, Literal

import numpy as np

from .. import pyunitwizard as puw


def _freeze_sequence(value: Any) -> Any:
    if isinstance(value, np.ndarray):
        value = value.tolist()
    if isinstance(value, list | tuple):
        return tuple(_freeze_sequence(item) for item in value)
    return value


def _non_negative_finite(name: str, value: float) -> float:
    value = float(value)
    if not np.isfinite(value) or value < 0.0:
        raise ValueError(f'{name} must be a finite non-negative number')
    return value


def _quantity_to_nm(name: str, value: Any) -> float:
    if puw.is_quantity(value):
        value = puw.get_value(value, to_unit='nm')
    return _non_negative_finite(name, value)


@dataclass(frozen=True)
class DFNDMeshConfig:
    """Configuration that determines the cached Delaunay substrate.

    ``triangulation_provider='trux'`` selects the experimental ordinary mesh
    provider. ``trux_tie_policy`` controls its explicit handling of ties.
    """

    selection: Any = 'all'
    structure_indices: Any = 0
    hydrogen_policy: str = 'exclude'
    radii_model: str = 'vdw'
    epsilon: float = 1e-7
    triangulation_provider: Literal['scipy', 'trux'] = 'scipy'
    trux_tie_policy: Literal['strict', 'symbolic'] = 'strict'

    def __post_init__(self) -> None:
        object.__setattr__(self, 'selection', _freeze_sequence(self.selection))
        object.__setattr__(
            self, 'structure_indices', _freeze_sequence(self.structure_indices)
        )
        object.__setattr__(self, 'epsilon', _quantity_to_nm('epsilon', self.epsilon))
        if self.hydrogen_policy not in {'exclude', 'include', 'provided_atoms'}:
            raise ValueError(
                "hydrogen_policy must be 'exclude', 'include', or 'provided_atoms'"
            )
        if self.radii_model not in {'vdw', 'protor', 'provided'}:
            raise ValueError("radii_model must be 'vdw', 'protor', or 'provided'")
        if self.triangulation_provider not in ('scipy', 'trux'):
            raise ValueError("triangulation_provider must be 'scipy' or 'trux'")
        if self.trux_tie_policy not in ('strict', 'symbolic') or (
            self.triangulation_provider != 'trux' and self.trux_tie_policy != 'strict'
        ):
            raise ValueError("trux_tie_policy must be 'strict' or 'symbolic' for T-Rux")

    def to_dict(self) -> dict[str, Any]:
        """Return the canonical mapping, retaining the established SciPy identity."""
        config = asdict(self)
        if self.triangulation_provider == 'scipy':
            del config['triangulation_provider'], config['trux_tie_policy']
        return config


@dataclass(frozen=True)
class DFNDQuery:
    """Probe-dependent DFND query that can reuse an existing substrate.

    With ``connectivity_policy='shared_faces'``, select
    ``dry_adjacency='positive_area'`` to connect dry cells across all
    common polygons, including coplanar faces with different diagonals.
    The default ``'face'`` uses shared atom triples.
    """

    probe_radius: float = 0.14  # nanometers (the 1.4 angstrom water probe)
    residence_tolerance: float = 0.0
    permeability_tolerance: float = 0.0
    transit_policy: str = 'with_connectors'
    gate_intrusion_policy: str = 'flag_only'
    dry_adjacency: str = 'face'
    physical_boundary: bool = True
    boundary_tolerance: float = 1e-7
    boundary_max_atoms: int = 512
    boundary_max_faces: int = 512
    boundary_max_events: int = 100_000
    boundary_max_path_tests: int = 4096
    boundary_max_associations: int = 4096
    connectivity_policy: str = 'local_capacity'

    def __post_init__(self) -> None:
        for name in (
            'probe_radius',
            'residence_tolerance',
            'permeability_tolerance',
            'boundary_tolerance',
        ):
            object.__setattr__(self, name, _quantity_to_nm(name, getattr(self, name)))
        if type(self.physical_boundary) is not bool:
            raise ValueError('physical_boundary must be a boolean')
        if self.boundary_tolerance <= 0:
            raise ValueError('boundary_tolerance must be positive')
        for name in (
            'boundary_max_atoms',
            'boundary_max_faces',
            'boundary_max_events',
            'boundary_max_path_tests',
            'boundary_max_associations',
        ):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
                raise ValueError(f'{name} must be a positive integer')
        if self.connectivity_policy not in {'local_capacity', 'shared_faces'}:
            raise ValueError(
                "connectivity_policy must be 'local_capacity' or 'shared_faces'"
            )
        if self.connectivity_policy == 'shared_faces' and (
            self.residence_tolerance
            or self.permeability_tolerance
            or self.gate_intrusion_policy != 'flag_only'
        ):
            raise ValueError(
                'shared_faces uses strict clearance for all atoms and requires zero tolerances and the default gate policy'
            )
        if self.transit_policy not in {'resident_only', 'with_connectors'}:
            raise ValueError(
                "transit_policy must be 'resident_only' or 'with_connectors'"
            )
        if self.gate_intrusion_policy not in {'flag_only', 'block_suspect'}:
            raise ValueError(
                "gate_intrusion_policy must be 'flag_only' or 'block_suspect'"
            )
        if self.dry_adjacency not in {'face', 'edge', 'vertex', 'positive_area'}:
            raise ValueError(
                "dry_adjacency must be 'face', 'edge', 'vertex', or 'positive_area'"
            )
        if (
            self.dry_adjacency == 'positive_area'
            and self.connectivity_policy != 'shared_faces'
        ):
            raise ValueError("dry_adjacency='positive_area' requires shared_faces")

    def replace(self, **overrides: Any) -> 'DFNDQuery':
        """Return a validated query with selected fields replaced."""
        return replace(self, **overrides)

    def to_dict(self) -> dict[str, Any]:
        """Return the canonicalizable query mapping used by result identity."""
        return asdict(self)
