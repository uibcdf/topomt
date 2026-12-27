"""Measure which annotated atoms limit a prescribed route."""

from collections.abc import Mapping
from typing import Any

from topomt import Topography
from topomt._ackredit import attributed
from topomt._private.arg_digestion.wall_profile import _labels, _text
from topomt.dfnd.feature_axial_throat import _steric_atoms
from topomt.dfnd.route_profile import _measure
from topomt.topography.route_profile import _annotate


def _profile(route, atoms, labels):
    """Keep the original exact BenchLab units for the independent controls."""
    return dict(
        radii_nm={i: atom[1] for i, atom in atoms.items()},
        **_annotate(_measure(route, atoms), labels),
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
        Incompatible source or route.
    ArithmeticError
        Distinct algebraic switches cannot be separated at the working precision.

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
