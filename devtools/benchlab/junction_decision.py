"""Select supported junction observations without construction landmarks."""

from devtools.benchlab.terminal_incidence import assess_fan
from topomt.dfnd._component_graph import _partition


def _eligible(candidates, report, cut_names) -> dict:
    gate = assess_fan(report, cut_names)
    openings = {str(i) for i in report['opening_ids']}
    accepted = {}
    for name, candidate in candidates.items():
        routes = candidate.get('routes', {})
        if (
            candidate['status'] != 'localized'
            or set(routes) != openings
            or not all(route['clear'] for route in routes.values())
        ):
            continue
        names = []
        for cut, decision in gate['candidates'].items():
            outcome = report['candidates'][cut]
            at = outcome.get('anchors', {}).get(name)
            if (
                decision['status'] == 'admitted'
                and at is not None
                and outcome['pieces'][at]['part_ids'] == decision['centers'][0]['parts']
            ):
                names.append(cut)
        if names:
            accepted[name] = {
                'center_nm': candidate['center_nm'],
                'extent': assess_fan(report, names),
            }
    return accepted


def choose_three(
    walls: dict, wall_report: dict, turns: dict, turn_report: dict
) -> dict:
    """Prefer wall fits with arm evidence, then physically clear turning routes."""
    for method, candidates, report, priorities in (
        ('wall', walls, wall_report, ('deep', 'shallow')),
        ('turn', turns, turn_report, ('3', '6')),
    ):
        if not report or not candidates:
            continue
        fresh = [
            name for name in report['candidates'] if name.split('/')[0] in candidates
        ]
        if len(report['opening_ids']) != 3 or not fresh:
            continue
        accepted = _eligible(candidates, report, fresh)
        for priority in priorities:
            positions = {
                n: p for n, p in accepted.items() if n.split('-')[0] == priority
            }
            if positions:
                return dict(status='supported', method=method, positions=positions)
    return dict(status='unresolved', positions={})


def common_extent_groups(extent: dict, report: dict) -> list[list[int]]:
    """Recover connected common parts with every admitted cut in place."""
    parts = set(extent['common_parts'])
    adjacency: dict[int, set[int]] = {i: set() for i in parts}
    closed = {
        i
        for name in extent['candidates']
        for i in report['candidates'][name]['blocked_portals']
    }
    for pid, row in report['overlay']['portals'].items():
        a, b = row['part_ids']
        if int(pid) not in closed and a in adjacency and b in adjacency:
            adjacency[a].add(b)
            adjacency[b].add(a)
    return _partition(adjacency, parts)


def _topology(cut):
    return {k: cut[k] for k in ('degrees', 'terminal_arms', 'internal_corridors')}


def four_mouth_support(inference: dict) -> dict:
    """Keep the first valid topology, its stable thinnings and wider alternatives."""
    widths = {r['extra_hops']: r for r in inference['widths'] if r['valid']}
    if not widths:
        return dict(status='unresolved', supports={})
    first = min(widths)
    if inference['first_width'] != first:
        raise ValueError('First valid width differs from the recorded inference')
    selected = _topology(widths[first])
    cuts = {f'width_{first}': widths[first]} | inference['thinned']
    return dict(
        status='supported_graph',
        first_width=first,
        selected=selected,
        supports={k: r['zones'] for k, r in cuts.items() if _topology(r) == selected},
        broader_widths={
            f'width_{i}': _topology(r) for i, r in widths.items() if i > first
        },
        extent_status='unresolved_physical_boundary',
    )


def two_mouth_support(off_transit: list[dict], cut_status: str | None = None) -> dict:
    """Describe supported side connectivity without identifying an exterior fork."""
    attached = [row for row in off_transit if len(row['transit_neighbors']) == 1]
    classification = 'unresolved'
    if cut_status == 'bypass':
        classification = 'checked_bypass'
    elif attached:
        classification = 'single_attachment'
    return dict(
        exterior_fork='abstained',
        classification=classification,
        attachment_groups=attached,
    )
