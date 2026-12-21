"""Admit the typed DFND mesh configuration at the public gateway."""

from typing import Any

from topomt._private.smonitor import ArgumentError


def digest_mesh_config(mesh_config: Any, caller: str | None = None) -> Any:
    """Accept the default sentinel or an existing DFNDMeshConfig instance."""
    if mesh_config is None:
        return None
    from topomt.dfnd.config import DFNDMeshConfig

    if isinstance(mesh_config, DFNDMeshConfig):
        return mesh_config
    raise ArgumentError(
        arg_name='mesh_config',
        value=mesh_config,
        caller=caller,
        reason='mesh_config must be None or an existing DFNDMeshConfig instance.',
    )
