"""Measure which annotated atoms limit a prescribed route on equal-radius controls."""

from collections import defaultdict
from collections.abc import Mapping
from fractions import Fraction as F
from itertools import groupby, pairwise
from typing import Any

from topomt import Topography
from topomt._ackredit import attributed
from topomt._private.arg_digestion.wall_profile import _labels, _text
from topomt.dfnd.core.probe_regions import along, cross, dot, sub
from topomt.dfnd.core.region_volume import _root
from topomt.dfnd.feature_axial_throat import _segment_sites, _steric_atoms
from topomt.dfnd.feature_route_access import _length
from topomt.tools.features.common.extent import _ratio, _total


def _runs(route):
    """Discard forward subdivisions while retaining bends and reversals."""
    keep: list[tuple[F, ...]] = []
    for point in route:
        p = tuple(map(F, point))
        if len(keep) >= 2:
            u, v = sub(keep[-1], keep[-2]), sub(p, keep[-1])
            if dot(u, v) > 0 and not any(cross(u, v)):
                keep.pop()
        keep.append(p)
    return keep


def _envelope(length2, sites):
    """Sweep the lower envelope after cancelling the common quadratic term."""
    ordered = sorted(sites, key=lambda s: (s.parameter, s.perpendicular2, s.source_id))
    stack: list[tuple[F, F, F, tuple[int, ...]]] = []
    for d, group in groupby(ordered, key=lambda s: s.parameter):
        first, *rest = group
        ids = (
            first.source_id,
            *(s.source_id for s in rest if s.perpendicular2 == first.perpendicular2),
        )
        intercept = first.perpendicular2 + length2 * d**2
        while stack:
            entry, previous, b, _ = stack[-1]
            start = (intercept - b) / (2 * length2 * (d - previous))
            # Equality retains an atom that limits just the crossing point.
            if start >= entry:
                break
            stack.pop()
        else:
            start = F(0)
        if start <= 1:
            stack.append((start, d, intercept, ids))
    for i, (start, d, intercept, ids) in enumerate(stack):
        end = stack[i + 1][0] if i + 1 < len(stack) else F(1)
        yield start, end, d, intercept, ids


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


def _scale(interval, factor):
    return interval[0] * factor, interval[1] * factor


def _profile(route, atoms, labels):
    radius = next(iter(atoms.values()))[1]
    offset = (F(0), F(0))
    stations: dict[F, dict] = {}
    spans = []
    for segment, (a, b) in enumerate(pairwise(_runs(route))):
        length2, sites = _segment_sites(a, b, atoms)
        length = _length(sub(b, a))
        for lo, hi, projection, intercept, ids in _envelope(length2, sites):
            minimum = max(lo, min(hi, projection))
            for t in {lo, hi, minimum}:
                parameter = segment + t
                if parameter not in stations:
                    stations[parameter] = dict(
                        position_nm=along(a, b, t),
                        arc_nm=_total([offset, _scale(length, t)]),
                        distance2=intercept + length2 * t * (t - 2 * projection),
                        ids=set(),
                    )
                stations[parameter]['ids'].update(ids)
            if lo < hi:
                spans.append(
                    dict(
                        **_support(ids, labels),
                        start_nm=stations[segment + lo]['arc_nm'],
                        end_nm=stations[segment + hi]['arc_nm'],
                        length_nm=_scale(length, hi - lo),
                        closest_nm=stations[segment + minimum]['arc_nm'],
                    )
                )
        offset = _total([offset, length])

    least = min(p['distance2'] for p in stations.values())
    ordered = []
    for _, p in sorted(stations.items()):
        squared = p.pop('distance2')
        lower, upper = _root(squared)
        if lower**2 == squared:
            upper = lower
        ordered.append(
            dict(
                **_support(tuple(sorted(p.pop('ids'))), labels),
                **p,
                clearance_nm=(lower - radius, upper - radius),
                limiting=squared == least,
            )
        )
    return dict(
        atom_radius_nm=radius,
        length_nm=offset,
        spans=spans,
        stations=ordered,
        **_allocation(ordered, spans, labels),
    )


def _allocation(stations, spans, labels):
    """Split a tied length once. An isolated contributor has zero length."""
    lengths = defaultdict(list)
    for span in spans:
        ids = span['atom_indices']
        share = _scale(span['length_nm'], F(1, len(ids)))
        for i in ids:
            lengths[i].append(share)
    atoms = sorted({i for p in stations for i in p['atom_indices']})
    by_atom = {i: _total(lengths[i]) for i in atoms}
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
    return dict(
        by_atom_nm=by_atom,
        by_label_nm=by_label,
        unknown_nm=unknown,
        coverage=_ratio(_total(by_label.values()), unknown),
    )


@attributed('component_analysis', route='benchlab')
def route_composition(
    topo: Topography,
    feature_id: str,
    route: Any,
    *,
    objective: str,
    source_id: str,
    atom_labels: Mapping[int, str | None],
    label_source: str,
) -> dict[str, Any]:
    """Assign original atom labels along one supplied strict route.

    Parameters
    ----------
    topo, feature_id
        Capture and registered DFND parent of the route.
    route, objective
        Ordered Cartesian length quantity and purpose of this traversal.
    source_id, atom_labels, label_source
        Original input identity, source index labels and their definition.

    Returns
    -------
    dict
        Public clearance and, on success, arc lengths and limiting atoms
        in nm with rational bounds. Each open span gives tied atoms equal
        weight. Missing labels retain their share.

    Raises
    ------
    ValueError
        Incompatible source, route or nonuniform atom radii.

    Examples
    --------
    >>> route_composition(topo, 'CHA-1', path, objective='direct',
    ...     source_id=source, atom_labels=labels, label_source='markers')  # doctest: +SKIP
    """
    data = getattr(topo, 'dfnd', None)
    context = topo.input_context
    if (
        context is None
        or data is None
        or data.input_context is None
        or context.source_id != data.input_context.source_id
        or tuple(context.atom_indices) != tuple(data.network.atom_indices_map)
    ):
        raise ValueError('Expected the original DFND source and atom map')
    labels = _labels(atom_labels)
    context.local_atom_indices(list(labels), source_id=source_id)
    label_source = _text('label_source')(label_source)
    objective = _text('objective')(objective)
    atoms = _steric_atoms(data.network)
    if len({r for _, r in atoms.values()}) != 1:
        raise ValueError('The linear envelope requires equal atom radii')
    clearance = topo.get_feature_route_clearance(feature_id, route)
    profile = None
    if clearance['status'] == 'measured':
        profile = _profile(clearance['route_nm'], atoms, labels)
    return dict(
        source_id=source_id,
        objective=objective,
        label_source=label_source,
        atom_labels=labels,
        weighting='equal_share_of_limiting_length',
        clearance=clearance,
        profile=profile,
    )


def hydrophobic_route(
    topo: Topography,
    feature_id: str,
    route: Any,
    *,
    objective: str,
    current_system: Any,
) -> dict[str, Any]:
    """Compare a verified wall with a traversal using the same site assignment.

    Parameters
    ----------
    topo, feature_id
        Strict parent captured with hydrophobic sites on the full graph.
    route, objective
        Supplied Cartesian length quantity and purpose of this traversal.
    current_system
        Full molecular source for the reference state and geometry check.

    Returns
    -------
    dict
        Wall with the original recognition evidence and the separately
        attributed route profile. Unmatched sites have no inferred polarity.

    Raises
    ------
    ValueError
        Missing or changed source, unavailable sites or incompatible geometry.

    Examples
    --------
    >>> hydrophobic_route(topo, 'CHA-1', path, objective='axial',
    ...     current_system=source)  # doctest: +SKIP
    """
    if current_system is None:
        raise ValueError('Verify the site assignment against the full source')
    wall = topo.get_feature_wall_profile(feature_id).hydrophobic_composition(
        current_system=current_system
    )
    # A limiting atom need not contribute positive area to the fixed-probe
    # wall. Read all selected labels from the original recognition record.
    sites = wall['sites']
    hits = set(sites['hydrophobic_atom_indices'])
    local = route_composition(
        topo,
        feature_id,
        route,
        objective=objective,
        source_id=wall['source_id'],
        atom_labels={
            i: 'match' if i in hits else 'unmatched'
            for i in wall['selected_atom_indices']
        },
        label_source=sites['method_definition'],
    )
    return dict(wall=wall, route=local)
