"""Qualify one central piece by its direct incidence to separate exterior arms."""

from collections import defaultdict

from devtools.benchlab import throat_volumes as tube
from devtools.benchlab.probe_access_volumes import _sum


def _candidate(original, outcome, portals):
    if outcome['status'] == 'unavailable':
        return dict(status='unavailable', sections=outcome['unavailable_sections'])
    regions = [row['part_ids'] for row in outcome['pieces']]
    members = {part: i for i, group in enumerate(regions) for part in group}
    owners = defaultdict(list)
    for i, piece in enumerate(outcome['pieces']):
        for mouth in piece['opening_ids']:
            owners[mouth].append(i)
    grouped = [
        row['opening_ids'] for row in outcome['pieces'] if len(row['opening_ids']) > 1
    ]
    divided = sorted(oid for oid, pieces in owners.items() if len(pieces) > 1)
    if set(owners) != original or divided or grouped:
        return dict(
            status='merged_or_split_openings',
            grouped_openings=grouped,
            divided_openings=divided,
            missing_openings=sorted(original - owners.keys()),
            unexpected_openings=sorted(owners.keys() - original),
        )

    arms = {oid: indices[0] for oid, indices in sorted(owners.items())}
    other = set(range(len(regions))) - set(arms.values())
    adjacency = defaultdict(lambda: defaultdict(list))
    for pid in outcome['blocked_portals']:
        a, b = (members[part] for part in portals[pid]['part_ids'])
        if a != b:
            adjacency[a][b].append(pid)
            adjacency[b][a].append(pid)
    centers = {
        i: {o: adjacency[i][a] for o, a in arms.items()}
        for i in sorted(other)
        if set(arms.values()) <= adjacency[i].keys()
    }
    if not centers:
        return dict(
            status='no_direct_center',
            enclosed=[
                dict(
                    parts=regions[i],
                    adjacent_openings=[
                        mouth for mouth, arm in arms.items() if arm in adjacency[i]
                    ],
                )
                for i in sorted(other)
            ],
        )
    return dict(
        status='admitted' if len(centers) == 1 else 'multiple_centers',
        centers=[
            dict(parts=regions[i], separating_portals=separators)
            for i, separators in centers.items()
        ],
        arms={oid: regions[i] for oid, i in arms.items()},
        unassigned_pieces=[regions[i] for i in sorted(other - centers.keys())],
    )


def assess_fan(report: dict, selection: list[str] | None = None) -> dict:
    """Check cut incidence and summarize distinguishable extents.

    A central piece must have no original mouths and meet a different
    one-mouth piece across a blocked portal fragment for every original
    mouth. Original mouths can span several parts of the same piece.
    Unassigned pieces and multiple core supports remain in the evidence.
    Input is one replay of a common physical arrangement. The stage
    evaluates connectivity within a parent and never registers a feature.
    """
    original = set(report['opening_ids'])
    if len(original) < 3:
        return dict(status='insufficient_openings', opening_ids=sorted(original))
    candidates = report['candidates']
    names = sorted(candidates if selection is None else selection)
    portals = {
        int(k): v for k, v in report.get('overlay', {}).get('portals', {}).items()
    }
    results = {n: _candidate(original, candidates[n], portals) for n in names}
    extents = defaultdict(list)
    for name, result in results.items():
        for center in result.get('centers', []):
            extents[tuple(sorted(center['parts']))].append(name)
    if not extents:
        return dict(status='no_extent', candidates=results, extents=[])

    supports = [set(ids) for ids in extents]
    core = set.intersection(*supports)
    possible = set.union(*supports)
    uncertain = possible - core
    summary = dict(
        status='single_extent' if len(supports) == 1 else 'multiple_extents',
        opening_ids=sorted(original),
        candidates=results,
        extents=[
            dict(parts=list(ids), candidates=names)
            for ids, names in sorted(extents.items())
        ],
        common_parts=sorted(core),
        possible_parts=sorted(possible),
        disputed_parts=sorted(uncertain),
    )
    bounds = {
        int(k): tube._interval(v) for k, v in report.get('part_volumes', {}).items()
    }
    if bounds:
        summary['volume_unit'] = report['volume_unit']
        summary['volumes'] = {
            label: tube._save(_sum(bounds[i] for i in ids))
            for label, ids in [
                ('common', core),
                ('possible', possible),
                ('disputed', uncertain),
            ]
        }
    return summary
