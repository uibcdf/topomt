"""Follow a registered wall back to its original MolSysMT groups."""

from copy import deepcopy
from dataclasses import dataclass
from math import isnan
from typing import Any, Literal

import molsysmt as msm

from devtools.benchlab.chamber_polarity import _WEIGHTS, _group_scores, _mean
from topomt import Topography
from topomt import pyunitwizard as puw
from topomt.dfnd.graph import DelaunayFlowNetwork
from topomt.dfnd.identity import _digest
from topomt.topography.wall_chemistry import _axis, _reference


@dataclass(frozen=True)
class _Source:
    frame: int
    selection: str | tuple[int, ...]
    hydrogen_policy: str
    radii_model: str
    geometry_key: str

    def resolve(self, source):
        full = msm.convert(
            source, to_form='molsysmt.MolSys', structure_indices=self.frame
        )
        geometry = DelaunayFlowNetwork._selected_geometry(
            full, self.selection, self.hydrogen_policy, self.radii_model
        )
        if _digest('wall-geometry-nm-v1', geometry) != self.geometry_key:
            raise ValueError('Selected geometry differs from the wall source')
        return full


def _column(full, field):
    # MolSysMT can return a floating NaN for a missing string cell.
    values = msm.get(full, element='group', **{field: True})
    return tuple(None if isinstance(v, float) and isnan(v) else v for v in values)


def _group_map(full):
    # Validate the original axis before selecting any local wall atoms.
    indices = _axis(msm.get(full, element='atom', group_index=True))
    group_ids = _column(full, 'group_id')
    names = _column(full, 'group_name')
    if (
        len(indices) != full.chemical_states.n_atoms
        or len(group_ids) != len(names)
        or any(v is not None and not isinstance(v, str) for v in names)
        or any(i < 0 or i >= len(names) for i in indices)
    ):
        raise ValueError('Invalid group map')
    return indices, group_ids, names


@dataclass(frozen=True)
class _SavedPolarity:
    _source: _Source
    _record: dict[str, Any]

    def read(self, *, current_system: Any = None) -> dict[str, Any]:
        """Return detached values and optionally check the original binding."""
        if current_system is not None:
            full = self._source.resolve(current_system)
            if _reference(full)[0] != self._record['chemical_graph_key']:
                raise ValueError('Changed reference state')
            if _digest('groups-v1', _group_map(full)) != self._record['group_map_key']:
                raise ValueError('Changed group assignment')
        result = deepcopy(self._record)
        result['source_check'] = 'historical' if current_system is None else 'verified'
        return result


def capture_polarity(
    topo: Topography,
    feature_id: str,
    source: Any,
    *,
    scale: Literal['grantham', 'zimmerman'],
) -> _SavedPolarity:
    """Assign an explicit group scale to one measured, source-indexed wall.

    Parameters
    ----------
    topo, feature_id
        A molecular DFND capture and a registered feature with wall areas.
    source
        Full MolSysMT source supplying the current reference and group map.
    scale
        MolSysMT polarity definition. Each lining atom inherits its group score.

    Returns
    -------
    _SavedPolarity
        Historical assignment, contributions and known means for three weights.

    Raises
    ------
    ValueError
        Missing or inconsistent molecular context, mapping, scale or geometry.

    Examples
    --------
    >>> saved = capture_polarity(topo, fid, system, scale='grantham')  # doctest: +SKIP
    >>> saved.read(current_system=system)['mean']['wall']  # doctest: +SKIP
    """
    context = topo.input_context
    if context is None or context.structure_index is None:
        raise ValueError('A molecular source with one selected frame is required')
    geometry = (
        context.atom_indices,
        puw.get_value(context.coordinates, to_unit='nm'),
        puw.get_value(context.radii, to_unit='nm'),
    )
    origin = _Source(
        context.structure_index,
        context.selection,
        context.hydrogen_policy,
        context.radii_model,
        _digest('wall-geometry-nm-v1', geometry),
    )
    full = origin.resolve(source)
    key, state, state_id = _reference(full)
    indices, group_ids, names = _group_map(full)
    wall = topo.get_feature_wall_profile(feature_id)
    members: dict[int, list[int]] = {}
    for atom in wall.wall_atom_indices:
        members.setdefault(indices[atom], []).append(atom)
    contributors = {g: names[g] for g in sorted(members)}
    assignment = _group_scores(full, contributors, scale)
    scores = assignment['group_scores']
    row = wall.composition(
        {
            i: str(g) if str(g) in scores else None
            for g, atoms in members.items()
            for i in atoms
        },
        label_source=f'MolSysMT {scale}, reference {state}, original group indices',
        source_id=context.source_id,
    )
    return _SavedPolarity(
        origin,
        dict(
            **assignment,
            composition=row,
            scale=scale,
            software_version=msm.__version__,
            state_index=state,
            state_id=state_id,
            chemical_graph_key=key,
            group_map_key=_digest('groups-v1', (indices, group_ids, names)),
            groups=tuple(
                dict(
                    index=g,
                    id=group_ids[g],
                    name=name,
                    wall_atom_indices=tuple(members[g]),
                )
                for g, name in contributors.items()
            ),
            mean={w: _mean(row, scores, w) for w in _WEIGHTS},
        ),
    )
