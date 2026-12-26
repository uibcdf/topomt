"""Relate source atom annotations to two measured surfaces of one feature."""

import json
from collections.abc import Mapping
from copy import deepcopy
from fractions import Fraction as F
from typing import TYPE_CHECKING, Any, Literal, TypedDict

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed, attribution_of
from topomt._private.arg_digestion.wall_profile import _composition_arguments
from topomt.tools.features.common.extent import _ratio, _total

from ._face_contacts import _SurfacePair
from .relations import PartOf

if TYPE_CHECKING:
    from .Topography import Topography
    from .wall_chemistry import _BoundSites


class _Share(TypedDict):
    status: Literal['exact', 'bounded', 'unresolved', 'undefined']
    interval: tuple[float, float] | None
    value: float | None


class _Population(_SurfacePair):
    count: int
    atom_indices: tuple[int, ...]


class _Label(_Population):
    fraction_of_known: dict[str, _Share]
    possible_fraction: dict[str, tuple[float, float] | None]


class _WallAtom(_SurfacePair):
    label: str | None
    region_ids: tuple[int, ...]


class _Composition(TypedDict):
    feature_id: str
    feature_type: str
    part_of: PartOf | None
    source_id: str
    structure_index: int | None
    mesh_key: str
    result_key: str
    component_key: str
    probe_radius: Any
    label_source: str
    atoms: dict[int, _WallAtom]
    total: _Population
    known: _Population
    unknown: _Population
    coverage: dict[str, _Share]
    labels: dict[str, _Label]
    source_attribution: dict[str, Any] | None
    wall_attribution: dict[str, Any]
    scientific_attribution: dict[str, Any]


class WallComposition(_Composition):
    """Composition of the positive-area wall under one categorical assignment."""

    method: Literal['supplied_atom_labels']


class HydrophobicWallComposition(_Composition):
    """Area fractions with the original full-graph MolSysMT recognition record."""

    method: Literal['molsysmt_hydrophobic_sites']
    sites: dict[str, Any]
    chemical_graph_key: str
    chemical_state_id: Any
    selected_atom_indices: tuple[int, ...]
    source_check: Literal['historical', 'verified']


def _share(part, other):
    """Divide disjoint measures, retaining the numerator in the denominator."""
    from topomt.dfnd.feature_volume import _outward

    bounds = _ratio(part, other)
    if bounds is None:
        status = 'undefined' if part[1] + other[1] == 0 else 'unresolved'
        return dict(status=status, interval=None, value=None)
    lo, hi = _outward(*bounds)
    # A narrow bound abutting zero or one still leaves absence or
    # complete coverage undecided.
    if (lo != hi and (lo == 0 or hi == 1)) or F(hi) - F(lo) > F(1, 10**12):
        return dict(status='unresolved', interval=(lo, hi), value=None)
    return dict(
        status='exact' if lo == hi else 'bounded',
        interval=(lo, hi),
        value=float(sum(bounds) / 2),
    )


def _fractions(selected, known, unknown):
    """Bound both extreme assignments of the still unclassified atoms."""
    from topomt.dfnd.feature_volume import _outward

    fractions = {}
    possible = {}
    for key, part in selected.items():
        # Both endpoints of the known total are sums over the same atoms.
        # Remove this group's summands to recover the other groups exactly.
        other = known[key][0] - part[0], known[key][1] - part[1]
        fractions[key] = _share(part, other)
        missing = unknown[key]
        low = _ratio(part, _total([other, missing]))
        high = _ratio(_total([part, missing]), other)
        possible[key] = (
            None if low is None or high is None else _outward(low[0], high[1])
        )
    return fractions, possible


def _population(ids, areas):
    from topomt.dfnd.opening_areas import _measurement

    count = F(len(ids))
    bounds = {
        'count': (count, count),
        'wall': _total(areas[i]['wall'] for i in ids),
        'contact': _total(areas[i]['contact'] for i in ids),
    }
    return dict(
        atom_indices=tuple(ids),
        count=len(ids),
        wall=_measurement(bounds['wall']),
        contact=_measurement(bounds['contact']),
    ), bounds


class FeatureWallProfile:
    """Keep the measured wall of one feature for repeated label assignments.

    Parameters
    ----------
    topography : Topography
        Historical DFND capture with shared-face connectivity.
    feature_id : str
        Registered wet parent or certified axial chamber.

    Raises
    ------
    ValueError
        The feature or its source mapping does not match the capture.

    Examples
    --------
    >>> wall = topo.get_feature_wall_profile('CHM-1')  # doctest: +SKIP
    >>> row = wall.composition({4: 'A'}, label_source='marker')  # doctest: +SKIP
    """

    def __init__(self, topography: 'Topography', feature_id: str) -> None:
        context = topography.input_context
        data = getattr(topography, 'dfnd', None)
        if (
            context is None
            or data is None
            or data.input_context is None
            or data.input_context.source_id != context.source_id
            or tuple(context.atom_indices) != tuple(data.network.atom_indices_map)
        ):
            raise ValueError('Expected the original DFND source and atom map')
        view = topography.get_feature_wall_areas(feature_id)
        self._source_id = context.source_id
        self._source_indices = frozenset(map(int, context.atom_indices))
        self._sites: _BoundSites | None = getattr(data.network, '_wall_sites', None)
        if self._sites is not None and (
            self._sites.source_id != context.source_id
            or self._sites.indices != tuple(context.atom_indices)
        ):
            raise ValueError('The site assignment belongs to another input')
        self._identity = dict(
            feature_id=feature_id,
            feature_type=view['feature_type'],
            part_of=view.get('part_of'),
            source_id=context.source_id,
            structure_index=view['structure_index'],
            mesh_key=view['mesh_key'],
            result_key=view['result_key'],
            component_key=view['component_key'],
            probe_radius=view['probe_radius'],
            source_attribution=view['source_attribution'],
        )
        self._attribution_json = json.dumps(view['scientific_attribution'])
        self._atoms = view['atoms']
        self._areas = {
            i: {
                kind: tuple(
                    F(puw.get_value(q, to_unit='nm**2')) for q in row[kind]['interval']
                )
                for kind in ('wall', 'contact')
            }
            for i, row in self._atoms.items()
        }
        self._total, _ = _population(self.wall_atom_indices, self._areas)

    @property
    def source_id(self) -> str:
        """Identity of the historical input that owns the source indices."""
        return self._source_id

    @property
    def wall_atom_indices(self) -> tuple[int, ...]:
        """Original indices of atoms presenting a positive-area wall patch."""
        return tuple(self._atoms)

    @_composition_arguments
    def composition(
        self,
        atom_labels: Mapping[int, str | None],
        *,
        label_source: str,
        source_id: str | None = None,
    ) -> WallComposition:
        """Measure how much of this wall presents each supplied label.

        Parameters
        ----------
        atom_labels : mapping
            Original atom indices to mutually exclusive labels. Omitted
            entries and None are unknown. Only wall atoms contribute.
        label_source : str
            Name the assignment, including model and state when applicable.
        source_id : str, optional
            Check the input identity supplied with a saved annotation.

        Returns
        -------
        WallComposition
            Counts and areas in nm², coverage, fractions among known atoms
            and possible whole-wall fractions including missing assignments.
            Read each fraction by 'count', 'wall' or 'contact'. A denominator
            that may vanish yields no fraction. The returned data are detached.

        Raises
        ------
        ArgumentError
            A label, source name or atom index is invalid.
        ValueError
            The supplied source or an index falls outside the capture.

        Examples
        --------
        >>> row = wall.composition({4: 'A', 5: 'B'}, label_source='test')  # doctest: +SKIP
        >>> row['coverage']['wall']['value']  # doctest: +SKIP
        """
        if source_id is not None and source_id != self.source_id:
            raise ValueError('The annotation source differs from this wall capture')
        if not self._source_indices.issuperset(atom_labels):
            raise ValueError('Unknown source atom index in wall annotations')
        return self._composition(atom_labels, label_source)

    def hydrophobic_composition(
        self, *, current_system: Any = None
    ) -> HydrophobicWallComposition:
        """Measure the share of this wall matched by MolSysMT hydrophobic sites.

        Parameters
        ----------
        current_system : molecular system, optional
            Recheck the full reference graph and selected frame geometry
            against this input. Omit to inspect the historical assignment.

        Returns
        -------
        HydrophobicWallComposition
            Matched and unmatched contributions plus the original assignment
            with its state, method, versions and attribution. Unmatched atoms
            have no implied polarity.

        Raises
        ------
        ValueError
            The capture lacks sites or the current input disagrees with it.

        Examples
        --------
        >>> wall = topo.get_feature_wall_profile('POC-1')  # doctest: +SKIP
        >>> row = wall.hydrophobic_composition(current_system=source)  # doctest: +SKIP
        >>> row['labels']['match']['fraction_of_known']['wall']  # doctest: +SKIP
        """
        binding = getattr(self, '_sites', None)
        if binding is None:
            raise ValueError("Capture DFND with wall_chemistry='hydrophobic_sites'")
        if current_system is not None:
            binding.verify(current_system)
        matches = set(binding.sites['hydrophobic_atom_indices'])
        labels = {
            i: 'match' if i in matches else 'unmatched' for i in self.wall_atom_indices
        }
        return self._composition(
            labels,
            binding.sites['method_definition'],
            binding,
            current_system is not None,
        )

    @attributed('component_analysis')
    def _composition(self, atom_labels, label_source, binding=None, verified=False):
        groups: dict[str, list[int]] = {
            name: [] for name in atom_labels.values() if name is not None
        }
        assignment: dict[str, Any] = dict(method='supplied_atom_labels')
        if binding is not None:
            groups = {'match': [], 'unmatched': []}
            assignment = dict(
                method='molsysmt_hydrophobic_sites',
                sites=deepcopy(binding.sites),
                chemical_graph_key=binding.chemical_graph_key,
                chemical_state_id=binding.state_id,
                selected_atom_indices=binding.indices,
                source_check='verified' if verified else 'historical',
            )
        labeled, missing = [], []
        atoms = {}
        for i, row in self._atoms.items():
            label = atom_labels.get(i)
            if label is None:
                missing.append(i)
            else:
                labeled.append(i)
                groups[label].append(i)
            atoms[i] = {**row, 'label': label, 'region_ids': tuple(row['region_ids'])}
        known, assigned = _population(labeled, self._areas)
        unknown, unassigned = _population(missing, self._areas)
        labels = {}
        for name, ids in sorted(groups.items()):
            group, selected = _population(ids, self._areas)
            fraction, possible = _fractions(selected, assigned, unassigned)
            labels[name] = dict(
                **group, fraction_of_known=fraction, possible_fraction=possible
            )
        return dict(
            **deepcopy(self._identity),
            **assignment,
            label_source=label_source,
            atoms=deepcopy(atoms),
            total=deepcopy(self._total),
            known=known,
            unknown=unknown,
            labels=labels,
            coverage={k: _share(assigned[k], unassigned[k]) for k in assigned},
            wall_attribution=attribution_of(self),
        )
