"""Verify physical arm and connector incidence on clipped channel pieces."""


def assign_partition(
    candidate: dict,
    portals: dict,
    arms: list[list[int]],
    connector: str | None,
    *,
    prefix: str = '',
) -> dict:
    """Check complete pieces and exactly the predicted local arm incidences."""
    if candidate['status'] != 'separating':
        return dict(status=candidate['status'])
    pieces = candidate['pieces']
    expected_mouths = {o for group in arms for o in group}
    mouth_pieces = {
        piece['opening_ids'][0]: i
        for i, piece in enumerate(pieces)
        if len(piece['opening_ids']) == 1
    }
    if mouth_pieces.keys() != expected_mouths or sum(
        len(r['opening_ids']) for r in pieces
    ) != len(expected_mouths):
        return dict(status='wrong_exterior_arms')
    locations = {
        f'j{i}': candidate['anchors'].get(f'{prefix}j{i}') for i in range(len(arms))
    }
    if connector is not None:
        locations[connector] = candidate['anchors'].get(f'{prefix}{connector}')
    locations.update({f'm{o}': i for o, i in mouth_pieces.items()})
    if set(locations.values()) != set(range(len(pieces))) or len(locations) != len(
        pieces
    ):
        return dict(status='unresolved_piece_assignment')
    expected = {
        tuple(sorted((f'j{i}', f'm{o}'))) for i, ids in enumerate(arms) for o in ids
    }
    if connector is not None:
        expected.update(tuple(sorted((connector, f'j{i}'))) for i in range(len(arms)))
    owner = {
        part: role
        for role, index in locations.items()
        for part in pieces[index]['part_ids']
    }
    contacts: dict[tuple[str, str], list[int]] = {}
    for pid in candidate['blocked_portals']:
        a, b = (owner[p] for p in portals[pid]['part_ids'])
        if a != b:
            contacts.setdefault((min(a, b), max(a, b)), []).append(pid)
    if set(contacts) != expected:
        return dict(
            status='wrong_incidence', contacts=[list(v) for v in sorted(contacts)]
        )
    return dict(
        status='admitted',
        roles={name: pieces[i]['part_ids'] for name, i in locations.items()},
        portals={f'{a}/{b}': sorted(ids) for (a, b), ids in sorted(contacts.items())},
    )


def side_piece(
    candidate: dict, portals: dict, mouths: list[int], distal: list[str]
) -> dict:
    """Require a separate mouthless piece and every blocked portal on its boundary."""
    if candidate['status'] != 'separating':
        return dict(status=candidate['status'])
    pieces = candidate['pieces']
    if len(pieces) != 2 or sorted(row['opening_ids'] for row in pieces) != [
        [],
        sorted(mouths),
    ]:
        return dict(status='unsupported_split')
    (i,) = [j for j, row in enumerate(pieces) if not row['opening_ids']]
    if not distal or any(candidate['anchors'].get(key) != i for key in distal):
        return dict(status='lost_distal_support')
    side_parts = pieces[i]['part_ids']
    blocked = candidate['blocked_portals']
    if not blocked or any(
        len(set(portals[p]['part_ids']).intersection(side_parts)) != 1 for p in blocked
    ):
        return dict(status='wrong_attachment')
    return dict(status='admitted', side_parts=side_parts, portals=blocked)
