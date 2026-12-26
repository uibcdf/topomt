"""Bind a molecular assignment to one original DFND input occurrence."""

from copy import deepcopy
from dataclasses import dataclass
from numbers import Integral
from typing import Any

import molsysmt as msm
import numpy as np

from topomt import pyunitwizard as puw
from topomt.dfnd.identity import _digest


def _reference(source):
    """Identify the complete ordered reference domain, including unselected atoms."""
    states = source.chemical_states
    if states is None or states.reference_chemical_state_index is None:
        raise ValueError('Wall assignment requires an explicit chemical reference')
    index = int(states.reference_chemical_state_index)
    payload = msm.convert(source, to_form='molsysmt.ChemicalStatesDict').to_dict(
        copy=False
    )
    state = payload['states'][index]
    # ChemicalStatesDict stores typed columns and null masks. Stable elements
    # and isotopes belong to the topology, outside those columns.
    elements = msm.get(source, element='atom', atom_type=True, isotope=True)
    key = _digest(
        'wall-reference-v1',
        (
            payload['schema'],
            payload['version'],
            payload['n_atoms'],
            elements,
            index,
            state['state_id'],
            state['connectivity_completeness'],
            state['atom_attributes'],
            state['bonds'],
        ),
    )
    return key, index, state['state_id']


def _axis(values):
    indices = np.asarray(values)
    if indices.ndim != 1 or indices.dtype.kind not in 'iu':
        raise ValueError('Invalid site assignment atom axis')
    return tuple(map(int, indices))


def _check_sites(sites, selected, count, index):
    matches = _axis(sites.get('hydrophobic_atom_indices'))
    evidence = sites.get('evidence') or {}
    state = sites.get('chemical_state_index')
    if (
        not isinstance(state, Integral)
        or isinstance(state, bool)
        or state != index
        or sites.get('method') != 'smarts_hydrophobic_atoms'
        or sites.get('scope') != 'full_source_recognition_then_selection'
        or sites.get('assume_complete_connectivity') is not False
        or evidence.get('kind') != 'declared_chemical_graph'
        or evidence.get('connectivity_completeness') != 'complete'
        or evidence.get('assume_complete_connectivity') is not False
        or not sites.get('method_definition')
        or not sites.get('smarts_patterns')
        or not all(sites.get('software', {}).get(k) for k in ('molsysmt', 'rdkit'))
        or _axis(sites.get('atom_source_indices')) != tuple(range(count))
        or sorted(_axis(sites.get('selected_atom_indices'))) != sorted(selected)
        or len(set(matches)) != len(matches)
        or not set(matches).issubset(selected)
    ):
        raise ValueError('Inconsistent full-source hydrophobic site assignment')


@dataclass(frozen=True)
class _BoundSites:
    source_id: str
    frame: int
    selection: str | tuple[int, ...]
    hydrogen_policy: str
    radii_model: str
    indices: tuple[int, ...]
    geometry_key: str
    chemical_graph_key: str
    state_id: Any
    sites: dict[str, Any]

    def verify(self, molecular_system: Any) -> None:
        """Recheck the original frame and graph without running recognition."""
        from topomt.dfnd.graph import DelaunayFlowNetwork

        full = msm.convert(
            molecular_system, to_form='molsysmt.MolSys', structure_indices=self.frame
        )
        if _reference(full)[0] != self.chemical_graph_key:
            raise ValueError('The full reference chemical graph changed')
        geometry = DelaunayFlowNetwork._selected_geometry(
            full, self.selection, self.hydrogen_policy, self.radii_model
        )
        if _digest('wall-geometry-nm-v1', geometry) != self.geometry_key:
            raise ValueError('The selected DFND geometry changed')


def _capture_sites(full, context):
    """Run the requested owner method once on the same frame as the mesh."""
    if not hasattr(msm.physchem, 'get_hydrophobic_sites'):
        raise NotImplementedError(
            'This MolSysMT version lacks physchem.get_hydrophobic_sites'
        )
    key, index, state_id = _reference(full)
    indices = tuple(map(int, context.atom_indices))
    sites = msm.physchem.get_hydrophobic_sites(
        full,
        selection=list(indices),
        chemical_state='reference',
        method='smarts_hydrophobic_atoms',
        assume_complete_connectivity=False,
    )
    _check_sites(sites, indices, full.chemical_states.n_atoms, index)
    geometry = (
        indices,
        puw.get_value(context.coordinates, to_unit='nm'),
        puw.get_value(context.radii, to_unit='nm'),
    )
    return _BoundSites(
        context.source_id,
        context.structure_index,
        context.selection,
        context.hydrogen_policy,
        context.radii_model,
        indices,
        _digest('wall-geometry-nm-v1', geometry),
        key,
        state_id,
        deepcopy(sites),
    )
