"""Read a saved route or attach source labels without remeasuring it."""

from collections import defaultdict
from collections.abc import Mapping
from copy import deepcopy
from fractions import Fraction as F
from typing import TYPE_CHECKING, Any, Literal, TypedDict

from topomt._ackredit import attributed, attribution_of
from topomt._private.arg_digestion.wall_profile import _composition_arguments
from topomt.tools.features.common.extent import _ratio, _total

from .wall_profile import _fractions, _Share, _share

if TYPE_CHECKING:
    from .input_context import InputContext
    from .Topography import FeatureRouteClearance
    from .wall_chemistry import _BoundSites


class _Span(TypedDict):
    atom_indices: tuple[int, ...]
    start_interval: tuple[Any, Any]
    end_interval: tuple[Any, Any]
    closest_interval: tuple[Any, Any]
    length_interval: tuple[Any, Any]


class _Station(TypedDict):
    atom_indices: tuple[int, ...]
    position_intervals: tuple[tuple[Any, Any], ...]
    arc_interval: tuple[Any, Any]
    clearance_interval: tuple[Any, Any]
    limiting: bool


class _Assignment(TypedDict):
    by_label: dict[str, tuple[int, ...]]
    missing: tuple[int, ...]
    coverage: F


class _AssignedSpan(_Span, _Assignment):
    pass


class _AssignedStation(_Station, _Assignment):
    pass


class _RouteLabel(TypedDict):
    length_interval: tuple[Any, Any]
    fraction_of_known: _Share
    possible_fraction: tuple[float, float] | None


class RouteComposition(TypedDict):
    """Annotation by share of limiting length on a measured traversal."""

    source_id: str
    selected_atom_indices: tuple[int, ...]
    objective: str
    clearance: 'FeatureRouteClearance'
    method: Literal['supplied_atom_labels', 'molsysmt_hydrophobic_sites']
    label_source: str
    weighting: Literal['equal_share_of_limiting_length']
    length_interval: tuple[Any, Any]
    by_atom: dict[int, tuple[Any, Any]]
    labels: dict[str, _RouteLabel]
    unknown_length_interval: tuple[Any, Any]
    coverage: _Share
    stations: tuple[_AssignedStation, ...]
    spans: tuple[_AssignedSpan, ...]
    route_attribution: dict[str, Any]
    scientific_attribution: dict[str, Any]


class HydrophobicRouteComposition(RouteComposition):
    """Limiting length grouped by the original MolSysMT site assignment."""

    sites: dict[str, Any]
    chemical_graph_key: str
    chemical_state_id: Any
    source_check: Literal['historical', 'verified']


def _support(ids, labels):
    grouped = defaultdict(list)
    for i in ids:
        grouped[labels.get(i)].append(i)
    missing = tuple(grouped.pop(None, ()))
    return dict(
        atom_indices=ids,
        by_label={name: tuple(group) for name, group in grouped.items()},
        missing=missing,
        coverage=1 - F(len(missing), len(ids)),
    )


def _annotate(geometry, labels):
    by_atom = geometry['by_atom_nm']
    groups: dict[str, list] = {name: [] for name in labels.values() if name is not None}
    missing: list[tuple[F, F]] = []
    for i, bounds in by_atom.items():
        label = labels.get(i)
        if label is None:
            missing.append(bounds)
        else:
            groups[label].append(bounds)
    by_label = {name: _total(group) for name, group in sorted(groups.items())}
    unknown = _total(missing)
    # If one class alone occupies the entire traversal, use its known
    # length directly. Summing rounded switch positions loses that identity.
    positive = [name for name, bounds in by_label.items() if bounds[1] > 0]
    if not positive:
        unknown = geometry['length_nm']
    elif len(positive) == 1 and not unknown[1]:
        by_label[positive[0]] = geometry['length_nm']

    def annotate(records):
        return [dict(row, **_support(row['atom_indices'], labels)) for row in records]

    return dict(
        length_nm=geometry['length_nm'],
        spans=annotate(geometry['spans']),
        stations=annotate(geometry['stations']),
        by_atom_nm=by_atom,
        by_label_nm=by_label,
        unknown_nm=unknown,
        coverage=_ratio(_total(by_label.values()), unknown),
    )


def _records(rows):
    """Expose outward length intervals while retaining exact internal lengths."""
    from topomt.dfnd.feature_axial_throat import _interval_nm

    for row in rows:
        out = dict(atom_indices=row['atom_indices'])
        if 'by_label' in row:
            out.update(
                by_label=row['by_label'],
                missing=row['missing'],
                coverage=row['coverage'],
            )
        if 'position_bounds_nm' in row:
            out.update(
                position_intervals=tuple(
                    _interval_nm(*bounds) for bounds in row['position_bounds_nm']
                ),
                arc_interval=_interval_nm(*row['arc_nm']),
                clearance_interval=_interval_nm(*row['clearance_nm']),
                limiting=row['limiting'],
            )
        else:
            out.update(
                start_interval=_interval_nm(*row['start_nm']),
                end_interval=_interval_nm(*row['end_nm']),
                length_interval=_interval_nm(*row['length_nm']),
                closest_interval=_interval_nm(*row['closest_nm']),
            )
        yield out


class FeatureRouteProfile:
    """Inspect the limiting atoms along an ordered route on one strict DFND parent.

    Parameters
    ----------
    context, objective, clearance, geometry, binding
        Internal records prepared by Topography.get_feature_route_profile.
        The saved profile describes the original frame and feature.

    Examples
    --------
    >>> axis = topo.get_feature_route_profile('CHA-1', path, objective='axis')  # doctest: +SKIP
    >>> axis.stations[0]['atom_indices']  # doctest: +SKIP
    """

    def __init__(
        self,
        context: 'InputContext',
        objective: str,
        clearance: 'FeatureRouteClearance',
        geometry: dict | None,
        binding: '_BoundSites | None',
    ) -> None:
        self._source_id = context.source_id
        self._indices = tuple(map(int, context.atom_indices))
        self._objective = objective
        self._clearance = deepcopy(clearance)
        self._geometry = geometry
        self._binding = deepcopy(binding)

    @property
    def source_id(self) -> str:
        """Original input occurrence for checking source-indexed annotations."""
        return self._source_id

    @property
    def feature_id(self) -> str:
        """Registered parent at the time of measurement."""
        return self._clearance['feature_id']

    @property
    def objective(self) -> str:
        """Caller-supplied purpose of the route."""
        return self._objective

    @property
    def clearance(self) -> 'FeatureRouteClearance':
        """Return the original route, endpoint openings and all-atom clearance."""
        return deepcopy(self._clearance)

    @property
    def status(self) -> Literal['measured', 'unresolved', 'unavailable']:
        """Return measured only when the full sequence of owners is known."""
        if self._geometry is None and self._clearance['status'] == 'measured':
            return 'unresolved'
        return self._clearance['status']

    @property
    def reason(self) -> str | None:
        """Report why the sequence could not be measured, when applicable."""
        if self._geometry is None and self._clearance['status'] == 'measured':
            return 'inseparable_events'
        return self._clearance['reason']

    @property
    def length_interval(self) -> tuple[Any, Any] | None:
        """Bound the complete traversal length in nm, including repeated legs."""
        from topomt.dfnd.feature_axial_throat import _interval_nm

        if self._geometry is None:
            return None
        return _interval_nm(*self._geometry['length_nm'])

    @property
    def spans(self) -> tuple[_Span, ...]:
        """Return limiting atoms on each open span, in traversal order."""
        return (
            () if self._geometry is None else tuple(_records(self._geometry['spans']))
        )

    @property
    def stations(self) -> tuple[_Station, ...]:
        """Return switches, bends and minima with position and clearance bounds."""
        return (
            ()
            if self._geometry is None
            else tuple(_records(self._geometry['stations']))
        )

    @_composition_arguments
    def composition(
        self,
        atom_labels: Mapping[int, str | None],
        *,
        label_source: str,
        source_id: str | None = None,
    ) -> RouteComposition:
        """Group traversal length by labels on locally limiting atoms.

        Parameters
        ----------
        atom_labels : mapping
            Original selected atom indices to labels. Absent entries and
            None retain their share as unknown.
        label_source : str
            Method, model and state of the supplied assignment.
        source_id : str, optional
            Require this exact input occurrence.

        Returns
        -------
        RouteComposition
            Per-atom and per-label length bounds in nm. Each tied atom
            receives an equal share of its span. Stations carry zero length.

        Raises
        ------
        ArgumentError
            Invalid labels or source names.
        ValueError
            The profile is incomplete or the annotation source differs.

        Examples
        --------
        >>> row = axis.composition({7:'side'}, label_source='marker')  # doctest: +SKIP
        """
        if source_id is not None and source_id != self.source_id:
            raise ValueError('The annotation source differs from this route')
        if not set(self._indices).issuperset(atom_labels):
            raise ValueError('Unknown source atom index in route annotations')
        return self._composition(atom_labels, label_source)

    def hydrophobic_composition(
        self, *, current_system: Any = None
    ) -> HydrophobicRouteComposition:
        """Group limiting length by the captured MolSysMT hydrophobic sites.

        Parameters
        ----------
        current_system : molecular system, optional
            Recheck the full reference graph and selected geometry. Omit
            for historical use.

        Returns
        -------
        HydrophobicRouteComposition
            Matched and unmatched lengths and the original site evidence.
            An unmatched site has no implied polarity.

        Raises
        ------
        ValueError
            Missing or stale assignment or incomplete profile.

        Examples
        --------
        >>> row = axis.hydrophobic_composition(current_system=source)  # doctest: +SKIP
        """
        binding = self._binding
        if binding is None:
            raise ValueError("Capture DFND with wall_chemistry='hydrophobic_sites'")
        if current_system is not None:
            binding.verify(current_system)
        matches = set(binding.sites['hydrophobic_atom_indices'])
        labels = {i: 'match' if i in matches else 'unmatched' for i in self._indices}
        return self._composition(
            labels,
            binding.sites['method_definition'],
            binding,
            current_system is not None,
        )

    @attributed('component_analysis')
    def _composition(self, labels, label_source, binding=None, verified=False):
        from topomt.dfnd.feature_axial_throat import _interval_nm

        if self._geometry is None:
            raise ValueError('A measured route profile is required')
        parts = _annotate(self._geometry, labels)
        known = _total(parts['by_label_nm'].values())
        unknown = parts['unknown_nm']
        assignment = dict(method='supplied_atom_labels')
        if binding is not None:
            assignment.update(
                method='molsysmt_hydrophobic_sites',
                sites=deepcopy(binding.sites),
                chemical_graph_key=binding.chemical_graph_key,
                chemical_state_id=binding.state_id,
                source_check='verified' if verified else 'historical',
            )
            for label in ('match', 'unmatched'):
                parts['by_label_nm'].setdefault(label, (F(0), F(0)))
        groups = {}
        for label, pair in parts['by_label_nm'].items():
            fraction, possible = _fractions(
                {'length': pair}, {'length': known}, {'length': unknown}
            )
            groups[label] = dict(
                length_interval=_interval_nm(*pair),
                fraction_of_known=fraction['length'],
                possible_fraction=possible['length'],
            )
        return dict(
            **assignment,
            source_id=self.source_id,
            selected_atom_indices=self._indices,
            objective=self.objective,
            clearance=self.clearance,
            weighting='equal_share_of_limiting_length',
            label_source=label_source,
            length_interval=self.length_interval,
            by_atom={i: _interval_nm(*pair) for i, pair in parts['by_atom_nm'].items()},
            labels=groups,
            unknown_length_interval=_interval_nm(*unknown),
            coverage=_share(known, unknown),
            stations=tuple(_records(parts['stations'])),
            spans=tuple(_records(parts['spans'])),
            route_attribution=attribution_of(self),
        )
