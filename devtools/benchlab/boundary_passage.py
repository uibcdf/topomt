"""Read passage between selected parts of a finite strict DFND boundary."""

from collections.abc import Iterable

from topomt._ackredit import attributed
from topomt.dfnd.data import DFNDData


@attributed('component_analysis')
def boundary_passage(
    data: DFNDData, side_a: Iterable[int], side_b: Iterable[int]
) -> dict:
    """Find common finite owners of two sets of free hull patches.

    Parameters
    ----------
    data
        One strict, finite shared-face query.
    side_a, side_b
        Disjoint sets of free hull patch IDs from this query. Supply every
        qualifying patch to test entire sides. An empty set denotes a side
        with no selected free support. Two sides can share an opening.

    Returns
    -------
    dict
        Endpoint incidences, common component IDs and status for precisely
        these sets. A connected pair may have many possible routes.

    Raises
    ------
    ValueError
        Missing strict geometry, overlapping selections or invalid support.
    """
    graph = data.dfn.region_graph
    if (
        not graph
        or graph['domain'] != 'closed_atomic_center_hull'
        or graph['contact'] != 'strict_positive_clearance'
    ):
        raise ValueError('Expected a strict shared_faces query on the center hull')
    patches = graph['patches']
    selected: tuple[set[int], set[int]] = set(), set()
    for i, side in enumerate((side_a, side_b)):
        for pid in side:
            if (
                type(pid) is not int
                or not 0 <= pid < len(patches)
                or not patches[pid]['on_hull']
            ):
                raise ValueError(f'Invalid free hull patch ID: {pid!r}')
            selected[i].add(pid)
    if not selected[0].isdisjoint(selected[1]):
        raise ValueError('Passage requires disjoint sets of hull patches')

    # An opening can wrap around several sides. Preserve its incidence on
    # each side, then intersect finite owners before any link to OCEAN.
    sides: list[list[dict]] = [[], []]
    remaining = selected[0] | selected[1]
    for opening in graph['openings']:
        cid = opening['component_id']
        for pid in opening['patch_ids']:
            if pid not in selected[0] and pid not in selected[1]:
                continue
            owners = {
                graph['nodes'][rid]['component_id']
                for rid in patches[pid]['region_ids']
            }
            if pid not in remaining or owners != {cid}:
                raise ValueError('Inconsistent hull patch ownership')
            remaining.remove(pid)
            sides[0 if pid in selected[0] else 1].append(
                dict(patch_id=pid, opening_id=opening['id'], component_id=cid)
            )
    if remaining:
        raise ValueError('Missing hull patch ownership')
    left, right = ({p['component_id'] for p in side} for side in sides)
    common = sorted(left & right)
    status = 'connected' if common else 'separate'
    if not left or not right:
        status = 'empty_side'
    return dict(
        result_key=data.dfn.parameters['result_key'],
        probe_radius_nm=data.dfn.query.probe_radius,
        sides=sides,
        component_ids=common,
        status=status,
        source_attribution=data.attribution,
    )
