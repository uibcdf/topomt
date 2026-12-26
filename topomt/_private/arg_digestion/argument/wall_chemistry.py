"""Admit only the qualified MolSysMT reference-state site assignment."""

from topomt._private.smonitor import ArgumentError


def digest_wall_chemistry(wall_chemistry, caller=None):
    if wall_chemistry is None or (
        isinstance(wall_chemistry, str) and wall_chemistry == 'hydrophobic_sites'
    ):
        return wall_chemistry
    raise ArgumentError(
        arg_name='wall_chemistry',
        value=wall_chemistry,
        caller=caller,
        reason="Use 'hydrophobic_sites' for the MolSysMT reference assignment.",
    )
