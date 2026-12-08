"""Depth births, growth and mergers on an original finite wet-region graph."""

from collections import defaultdict
from itertools import chain

from devtools.benchlab.junction_graph import _depth_tree, _distances


def bottom_up(adjacency: dict[int, set[int]], mouth_regions: set[int]) -> dict:
    """Raise a cut from below the deepest wet region to the nearest-mouth layer.

    Parameters
    ----------
    adjacency
        One nonempty, connected undirected component. Edges are interior
        face-patch or seam crossings. Node IDs identify the original regions.
    mouth_regions
        All incident regions of all resolved hull openings of the component.
        These have depth zero. An empty set denotes an enclosed component.

    Returns
    -------
    dict
        Integer hop depths, superlevel components and a count-preserving
        column order for the depth plot. Each plateau retains crossings to
        higher components. The minimum region ID names a birth plateau;
        all its equally deep regions remain in the record. Group IDs are
        local to a level. Ocean depths and the tree are undefined if enclosed.

    Raises
    ------
    ValueError
        The input is not a single undirected component with valid mouth seeds.
    """
    if (
        not adjacency
        or not mouth_regions <= adjacency.keys()
        or any(
            v == u or v not in adjacency.get(u, ())
            for v, neighbors in adjacency.items()
            for u in neighbors
        )
    ):
        raise ValueError('Expected an undirected wet component and valid mouth regions')
    depths = _distances(adjacency, mouth_regions or {min(adjacency)})
    if depths.keys() != adjacency.keys():
        raise ValueError('The input contains disconnected wet regions')
    if not mouth_regions:
        return dict(status='enclosed', depths=None, levels=None, region_order=None)

    levels = [dict(depth=max(depths.values()) + 1, groups=[])]
    previous: dict[int, dict] = {}
    columns: dict[int, list[int]] = {}
    for cut in _depth_tree(adjacency, depths):
        owner = {v: i for i, g in previous.items() for v in g['region_ids']}
        current, new_columns = {}, {}
        for source in cut['groups']:
            gid = source['id']
            children = sorted(
                source['higher_group_ids'], key=lambda i: previous[i]['peaks'][0]
            )
            peaks = sorted(p for i in children for p in previous[i]['peaks']) or [gid]
            event = (
                'birth' if not children else 'grow' if len(children) == 1 else 'merge'
            )
            additions: dict[int, list[int]] = defaultdict(list)
            plateaus = []
            for plateau in source['plateaus']:
                contacts: dict[int, list[list[int]]] = defaultdict(list)
                for v in plateau:
                    for u in sorted(adjacency[v]):
                        if u in owner:
                            contacts[owner[u]].append([v, u])
                plateaus.append(dict(region_ids=plateau, contacts=dict(contacts)))
                if children:
                    # Keep each new plateau beside an incident child. A tied
                    # pass can touch several children; contacts retain all of them.
                    first = next(i for i in children if i in contacts)
                    additions[first].extend(plateau)
            new_columns[gid] = (
                list(chain.from_iterable(columns[i] + additions[i] for i in children))
                if children
                else list(source['region_ids'])
            )
            current[gid] = dict(
                id=gid,
                event=event,
                peaks=peaks,
                higher_group_ids=children,
                region_ids=source['region_ids'],
                plateaus=plateaus,
            )
        levels.append(dict(depth=cut['depth'], groups=list(current.values())))
        previous, columns = current, new_columns
    (order,) = columns.values()
    return dict(status='resolved', depths=depths, levels=levels, region_order=order)
