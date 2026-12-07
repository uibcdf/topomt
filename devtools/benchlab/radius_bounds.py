"""Bound finite-hull access when atomic radii vary independently."""

from fractions import Fraction
from numbers import Integral
from typing import Any, Literal

import numpy as np

from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.core.probe_regions import cross, dot, sub
from topomt.dfnd.data import DFNDData


def _ordered_sites(data):
    graph = data.dfn.region_graph
    if (
        graph is None
        or graph['domain'] != 'closed_atomic_center_hull'
        or graph['contact'] != 'strict_positive_clearance'
    ):
        raise ValueError(
            'Both bounds require strict shared_faces results on the center hull'
        )
    atoms = data.mesh.atoms
    order = np.argsort(atoms.index_map)
    ids = atoms.index_map[order]
    if np.any(ids[1:] == ids[:-1]):
        raise ValueError('The radius bounds require unique source atom IDs')
    return ids, atoms.coords[order], atoms.radii[order]


def _facet_sites(ids, centers, triple):
    """Select the entire exposed plane, including coplanar Delaunay triangles."""
    if (
        not isinstance(triple, (tuple, list))
        or len(triple) != 3
        or any(isinstance(i, bool) or not isinstance(i, Integral) for i in triple)
        or len(set(triple)) != 3
        or not set(triple).issubset(ids)
    ):
        raise ValueError('A hull facet requires three distinct source atom IDs')
    points = {i: tuple(map(Fraction, p)) for i, p in zip(ids, centers, strict=True)}
    a, b, c = (points[i] for i in triple)
    normal = cross(sub(b, a), sub(c, a))
    heights = {i: dot(normal, sub(p, a)) for i, p in points.items()}
    low, high = min(heights.values()), max(heights.values())
    if low == high or low < 0 < high:
        raise ValueError('The three source atoms must define a supporting hull facet')
    return {int(i) for i, value in heights.items() if value == 0}


def _target_patches(data, location, facet):
    """None means unknown, empty means the anchor cannot reach the target."""
    access = location['access']
    if access in ('unresolved', 'outside'):
        return None
    if access != 'open':
        return []
    patches = data.dfn.region_graph['patches']
    return sorted(
        pid
        for opening in location['openings']
        for pid in opening['patch_ids']
        if facet is None or facet.issuperset(patches[pid]['atom_indices'])
    )


def _access_bounds(small, large):
    # Exclusion, residence without escape, and residence with escape are
    # ordered by inclusion. A known fit can survive a missing region assignment.
    rank = {'excluded': 0, 'enclosed': 1, 'open': 2}
    lo, hi = small['access'], large['access']
    if (lo in rank and hi in rank and rank[lo] < rank[hi]) or (
        small['fit'] != 'free' and large['fit'] == 'free'
    ):
        raise ValueError('Endpoint access contradicts inclusion of the free sets')
    if hi == 'open':
        return 'robust_open'
    if lo == 'excluded':
        return 'robust_excluded'
    if lo == 'enclosed' and large['fit'] == 'free':
        return 'robust_enclosed'
    if (lo in rank and hi in rank and lo != hi) or (
        small['fit'] == 'free' and hi == 'excluded'
    ):
        return 'model_dependent'
    return 'unresolved'


def bound_anchor_access(
    smallest_atoms: DFNDData,
    largest_atoms: DFNDData,
    coordinates: Any,
    *,
    facet_atoms: tuple[int, int, int] | None = None,
    backend: Literal['auto', 'python', 'rust'] = 'auto',
) -> dict[str, Any]:
    """Bound an anchor's residence and escape over a box of atomic radii.

    Parameters
    ----------
    smallest_atoms, largest_atoms : DFNDData
        Strict results at the componentwise minimum and maximum atomic radii.
        Every combination of intermediate radii must be admissible. Source
        atoms, centers, probe radius, frame and finite hull must agree.
    coordinates : length quantity
        Fixed Cartesian position of the probe center.
    facet_atoms : tuple of three source atom IDs, optional
        Three noncollinear centers on a supporting plane. Any opening on that
        entire hull facet is a target. By default any hull opening qualifies.
    backend : {'auto', 'python', 'rust'}
        Backend for locating the fixed anchor in each strict result.

    Returns
    -------
    dict
        Global access classification, reachability of the specified target,
        per-atom bounds in nm, and both endpoint queries with their local
        supporting patch IDs. A model-dependent result has two admissible
        witnesses. Missing evidence can leave either question unresolved.

    Raises
    ------
    ValueError
        The models do not form an ordered pair, the anchor or target is
        invalid, or their evidence violates free-set inclusion.
    """
    ids, centers, lower = _ordered_sites(smallest_atoms)
    upper_ids, upper_centers, upper = _ordered_sites(largest_atoms)
    if not np.array_equal(ids, upper_ids):
        raise ValueError('Both models must have the same source atom IDs')
    if not np.array_equal(centers, upper_centers):
        raise ValueError('Atom centers must stay fixed by source ID')
    if np.any(lower > upper):
        raise ValueError('Each lower atomic radius must be at most its upper bound')
    if smallest_atoms.dfn.query.probe_radius != largest_atoms.dfn.query.probe_radius:
        raise ValueError('The probe radius must stay fixed')
    facet = None if facet_atoms is None else _facet_sites(ids, centers, facet_atoms)
    endpoints = {}
    for name, data in (
        ('smallest_atoms', smallest_atoms),
        ('largest_atoms', largest_atoms),
    ):
        location = locate_anchor(data, coordinates, backend=backend)
        endpoints[name] = dict(
            location=location, target_patch_ids=_target_patches(data, location, facet)
        )
    small, large = (v['location'] for v in endpoints.values())
    if small['structure_index'] != large['structure_index']:
        raise ValueError('The atomic-radius study requires the same frame')
    if small['hull'] != large['hull'] and 'unresolved' not in (
        small['hull'],
        large['hull'],
    ):
        raise ValueError('Fixed centers disagree on the anchor position in the hull')
    if 'outside' in (small['hull'], large['hull']):
        access = reach = 'outside'
    else:
        access = _access_bounds(small, large)
        small_patches, large_patches = (
            v['target_patch_ids'] for v in endpoints.values()
        )
        if small_patches == [] and large_patches:
            raise ValueError(
                'Endpoint target reachability contradicts free-set inclusion'
            )
        if large_patches:
            reach = 'always'
        elif small_patches == []:
            reach = 'never'
        elif small_patches and large_patches == []:
            reach = 'model_dependent'
        else:
            reach = 'unresolved'
    return dict(
        radius_family='independent_closed_intervals',
        radius_bounds_nm=[
            dict(atom_index=int(i), lower_nm=float(a), upper_nm=float(b))
            for i, a, b in zip(ids, lower, upper, strict=True)
        ],
        varied_atom_indices=ids[lower != upper].tolist(),
        target=(
            dict(kind='any_hull_opening')
            if facet is None
            else dict(kind='hull_facet', atom_indices=sorted(facet))
        ),
        endpoints=endpoints,
        access=access,
        target_reachability=reach,
    )
