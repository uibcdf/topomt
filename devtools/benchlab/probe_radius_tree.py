"""Follow finite DFN regions and hull openings across a static probe sweep."""

from fractions import Fraction
from itertools import groupby, pairwise
from math import isqrt
from numbers import Real
from typing import Any, Literal

import numpy as np

from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd._radius_lineage import _events, _interval, _opening_id, _radius_cut
from topomt.dfnd.data import DFNDData


def _cut(data, anchors, mouth_points, backend):
    cut = _radius_cut(data)
    mouth_locations = {}
    for name, point in mouth_points.items():
        loc = locate_anchor(data, point, backend=backend)
        if loc['hull'] not in ('boundary', 'unresolved'):
            raise ValueError(f'Mouth witness {name!r} must lie on the hull boundary')
        mouth_locations[name] = dict(**loc, opening_id=_opening_id(loc))
    return dict(
        cut,
        anchors={
            name: locate_anchor(data, p, backend=backend) for name, p in anchors.items()
        },
        mouth_points=mouth_locations,
    )


def _radii_nm(probe_radii):
    if not puw.is_quantity(probe_radii) or not puw.check(
        probe_radii, dimensionality={'[L]': 1}
    ):
        raise ValueError('Probe radii require an explicit length quantity')
    values = np.asarray(puw.get_value(probe_radii))
    if values.ndim != 1 or any(
        isinstance(v, bool) or not isinstance(v, Real) for v in values.tolist()
    ):
        raise ValueError('Probe radii must be a vector of real lengths')
    radii = sorted(map(float, puw.get_value(probe_radii, to_unit='nm')), reverse=True)
    if (
        len(radii) < 2
        or len(radii) != len(set(radii))
        or not np.isfinite(radii).all()
        or min(radii) < 0
    ):
        raise ValueError(
            'Provide at least two distinct, finite, nonnegative probe radii'
        )
    return radii


def _local_fit(atoms, anchor_nm):
    """Enclose the minimum signed clearance and retain exact radical supports."""
    center = tuple(map(Fraction, anchor_nm))
    scale = 2**64
    bounds = []
    for atom, p, radius in zip(atoms.index_map, atoms.coords, atoms.radii, strict=True):
        distance2 = sum((v - Fraction(x)) ** 2 for v, x in zip(center, p, strict=True))
        root = isqrt(distance2.numerator * scale**2 // distance2.denominator)
        lower = Fraction(root, scale)
        upper = lower if lower**2 == distance2 else Fraction(root + 1, scale)
        radius = Fraction(radius)
        bounds.append((lower - radius, upper - radius, int(atom), distance2, radius))
    lower, upper = min(b[0] for b in bounds), min(b[1] for b in bounds)
    return dict(
        lower_nm=str(lower),
        upper_nm=str(upper),
        candidates=[
            dict(
                atom_index=atom,
                squared_distance_nm2=str(squared),
                atomic_radius_nm=str(radius),
            )
            for lo, _, atom, squared, radius in bounds
            if lo <= upper
        ],
    )


def probe_radius_tree(
    data: DFNDData,
    probe_radii: Any,
    *,
    anchors: dict[str, Any] | None = None,
    mouth_points: dict[str, Any] | None = None,
    backend: Literal['auto', 'python', 'rust'] = 'auto',
) -> dict[str, Any]:
    """Construct the region merge tree and boundary-opening history at sampled radii.

    Parameters
    ----------
    data : DFNDData
        Strict single-frame result. All radii share its atomic model and mesh.
    probe_radii : length quantity
        Vector of distinct radii, processed from largest to smallest.
    anchors, mouth_points : dict of length quantities, optional
        Named fixed Cartesian positions and named positions on the hull. Every
        finite region and opening is tracked even when it has no named point.
    backend : {'auto', 'python', 'rust'}
        Backend for reprobes and for locating witnesses in receiving cuts.

    Returns
    -------
    dict
        Per-radius cuts, region and opening inclusions, observed joins and
        first appearances. Each named anchor has an all-atom signed clearance
        enclosed by rational bounds at most 2**-64 nm apart. IDs belong
        to one cut. Missing inclusion evidence
        leaves the corresponding interval events unresolved. Events between two
        cuts are bracketed and can include unobserved intermediate branches.

    Raises
    ------
    ValueError
        The input is unsuitable or a membership contradicts free-set inclusion.
    """
    graph = data.dfn.region_graph
    if (
        graph is None
        or graph['domain'] != 'closed_atomic_center_hull'
        or graph['contact'] != 'strict_positive_clearance'
    ):
        raise ValueError('Probe-radius trees require a strict shared_faces result')
    levels: list[dict[str, Any]] = []
    intervals = []
    for radius in _radii_nm(probe_radii):
        current = (
            data
            if radius == data.dfn.query.probe_radius
            else data.at_probe(
                puw.quantity(radius, 'nm'),
                backend=backend,
            )
        )
        cut = _cut(current, anchors or {}, mouth_points or {}, backend)
        if levels:
            intervals.append(
                _interval(levels[-1], cut, current, backend, locator=locate_anchor)
            )
        levels.append(cut)
    return dict(
        scope='finite_regions_and_hull_openings_at_sampled_radii',
        levels=levels,
        intervals=intervals,
        local_fit={
            n: _local_fit(data.mesh.atoms, p['anchor_nm'])
            for n, p in levels[0]['anchors'].items()
        },
    )


def _connection(source, target, boundary_point):
    if source['access'] == 'outside' or (
        target is not None and target['access'] == 'outside'
    ):
        return 'outside', None
    if source['access'] == 'excluded':
        return 'anchor_excluded', False
    if target is not None and target['access'] == 'excluded':
        return 'target_excluded', False
    if source['access'] == 'unresolved' or (
        target is not None and target['access'] == 'unresolved'
    ):
        return 'unresolved', None
    if target is None:
        return source['access'], source['access'] == 'open'
    if boundary_point and target['opening_id'] is None:
        return 'unresolved', None
    joined = source['component_id'] == target['component_id']
    return ('same_finite_region' if joined else 'different_finite_regions'), joined


def access_bracket(
    series: dict[str, Any],
    anchor: str,
    *,
    other_anchor: str | None = None,
    mouth_point: str | None = None,
) -> dict[str, Any]:
    """Bound a named anchor's limiting probe radius from the sampled cuts.

    Parameters
    ----------
    series : dict
        Result of `probe_radius_tree` on one fixed atomic model.
    anchor : str
        Starting anchor in the finite hull.
    other_anchor, mouth_point : str, optional
        One interior target or one fixed boundary witness. Omitting both asks
        whether any hull opening is reachable.

    Returns
    -------
    dict
        Largest passing and smallest failing probes in nm, with their fit,
        result identity and membership evidence. A missing endpoint is
        recorded as a one-sided bound. A blocked boundary witness diagnoses
        its position. Closure of an entire window needs its own evidence.

    Raises
    ------
    ValueError
        Both targets are selected or the measured cuts violate nesting.
    KeyError
        A name was not included when constructing the tree.
    """
    if other_anchor is not None and mouth_point is not None:
        raise ValueError('Select at most one target for the access bracket')
    passing, failing = None, None
    unresolved = []
    outside = False
    for cut in series['levels']:
        source = cut['anchors'][anchor]
        target = None
        if other_anchor is not None:
            target = cut['anchors'][other_anchor]
        if mouth_point is not None:
            target = cut['mouth_points'][mouth_point]
        reason, connected = _connection(source, target, mouth_point is not None)
        r = cut['probe_radius_nm']
        if connected is None:
            if reason == 'outside':
                outside = True
            else:
                unresolved.append(r)
            continue
        witness = dict(
            probe_radius_nm=r,
            result_key=cut['result_key'],
            anchor_fit=source['fit'],
            anchor_component=source['component_id'],
            target_component=target['component_id'] if target else None,
            reason=reason,
        )
        if connected and (passing is None or r > passing['probe_radius_nm']):
            passing = witness
        if not connected and (failing is None or r < failing['probe_radius_nm']):
            failing = witness
    if outside:
        if passing or failing:
            raise ValueError('A fixed position changed hull membership')
        status = 'outside'
    elif passing and failing:
        if passing['probe_radius_nm'] >= failing['probe_radius_nm']:
            raise ValueError('Named access contradicts free-set inclusion')
        status = 'bracketed'
    elif passing:
        status = 'lower_bound_only'
    elif failing:
        status = 'upper_bound_only'
    else:
        status = 'unresolved'
    return dict(
        status=status,
        anchor=anchor,
        other_anchor=other_anchor,
        mouth_point=mouth_point,
        largest_passing=passing,
        smallest_failing=failing,
        unresolved_radii_nm=unresolved,
    )


def five_node_control(*, reverse: bool = False) -> dict[str, Any]:
    """Cut the analytic five-node chain and follow the regions through each cut.

    The two terminal nodes are distinct boundary points at every radius.
    Reversing the spatial order exchanges the displayed siblings.
    """
    positions = [
        ('left_end', 2),
        ('left', 3),
        ('throat', 1),
        ('right', 3),
        ('right_end', 2),
    ]
    if reverse:
        positions.reverse()
    levels: list[dict[str, Any]] = []
    for r in (3, 2.5, 2, 1.5, 1, 0.8):
        runs = [
            list(run)
            for free, run in groupby(positions, key=lambda n: n[1] > r)
            if free
        ]
        groups: list[dict[str, Any]] = [
            dict(id=i, members=[name for name, _ in run]) for i, run in enumerate(runs)
        ]
        mouths = [
            dict(id=i, name=name, component_id=g['id'])
            for i, name in enumerate(('left_end', 'right_end'))
            for g in groups
            if name in g['members']
        ]
        levels.append(dict(probe_radius_angstrom=r, regions=groups, openings=mouths))
    intervals = []
    for high, low in pairwise(levels):
        region_of = {name: g['id'] for g in low['regions'] for name in g['members']}
        mouth_of = {o['name']: o['id'] for o in low['openings']}
        regions = [
            dict(larger_id=g['id'], smaller_id=region_of[g['members'][0]])
            for g in high['regions']
        ]
        mouths = [
            dict(larger_id=o['id'], smaller_id=mouth_of[o['name']])
            for o in high['openings']
        ]
        intervals.append(
            dict(
                larger_probe_angstrom=high['probe_radius_angstrom'],
                smaller_probe_angstrom=low['probe_radius_angstrom'],
                regions=_events(high['regions'], low['regions'], regions),
                openings=_events(high['openings'], low['openings'], mouths),
            )
        )
    return dict(positions=positions, levels=levels, intervals=intervals)
