"""Read the public registry first and reconcile detached observations later."""

from collections import Counter


def read_registry(topo) -> list[dict]:
    """Read strict parents, physical openings and reciprocal links via public IDs.

    Use only the registry and documented depth and channel operations.
    Preserve refusals, empty registries and undefined depths.
    """
    rows = []
    for record in topo.to_records():
        fid = record['id']
        feature = topo[fid]
        row = dict(
            record,
            source_id=feature.source_id,
            atoms=sorted(feature.atom_indices)
            if feature.atom_indices is not None
            else None,
            parents=sorted(topo.parents_of(fid, as_feature_ids=True)),
            children=sorted(topo.children_of(fid, as_feature_ids=True)),
        )
        rows.append(row)
        if record['type'] == 'mouth':
            row['patch_ids'] = list(feature.patch_ids)
            continue
        try:
            depth = topo.get_feature_depth_profile(fid)
        except ValueError as error:
            row['depth_error'] = str(error)
            continue
        row.update(
            result_key=depth['result_key'],
            component_key=depth['component_key'],
            region_ids=sorted(depth['regions']),
            status=depth['status'],
            max_depth_hops=depth['max_depth_hops'],
            openings=[dict(id=k, **v) for k, v in sorted(depth['openings'].items())],
        )
        if record['type'] in ('channel', 'branched_channel'):
            try:
                profile = topo.get_channel_mouth_profile(fid)
            except (ValueError, ArithmeticError) as error:
                row['passage_error'] = str(error)
                continue
            row['passage'] = {
                k: profile[k]
                for k in (
                    'feature_id',
                    'component_id',
                    'component_key',
                    'result_key',
                    'probe_radius_nm',
                    'distance_unit',
                    'jump_rule',
                    'mouths',
                )
            }
            row['passage']['regions'] = [
                dict(id=k, **v) for k, v in sorted(profile['regions'].items())
            ]
    return rows


def transfer_errors(public: list[dict], native: dict) -> list[str]:
    """Check this panel's visible parents and eligible mouths.

    Component keys identify candidates within a query. Compare region and
    patch incidences independently, including when all atom sets coincide.
    """
    errors = []
    parents = [r for r in public if r['type'] != 'mouth']
    mouths = [r for r in public if r['type'] == 'mouth']
    if len({r['id'] for r in public}) != len(public):
        errors.append('duplicate feature ID')
    suppressed = set(native.get('suppressed', []))
    keys = {c['component_key'] for c in native['components']}
    if len(suppressed) != len(native.get('suppressed', [])) or not suppressed <= keys:
        errors.append('invalid or duplicate suppression')
    components = [
        c for c in native['components'] if c['component_key'] not in suppressed
    ]
    if Counter(p['source_id'] for p in parents) != Counter(
        c['component_key'] for c in components
    ):
        errors.append('missing, duplicate or unexpected parent')
    used = []
    for component in components:
        key = component['component_key']
        matches = [p for p in parents if p['source_id'] == key]
        if len(matches) != 1:
            continue
        parent = matches[0]
        fid = parent['id']
        if (
            parent.get('component_key') != key
            or parent.get('result_key') != native['result_key']
            or parent['type'] != component['family']
            or parent['atoms'] != component['atoms']
            or parent.get('region_ids') != component['region_ids']
            or parent['parents']
        ):
            errors.append(f'{fid} parent identity or support')
        openings = component['openings']
        if parent.get('status') != ('open' if openings else 'enclosed'):
            errors.append(f'{fid} exterior access')
        observed = parent.get('openings', [])
        if [o['id'] for o in observed] != [o['id'] for o in openings]:
            errors.append(f'{fid} opening ownership')
            continue
        expected_children = []
        for actual, expected in zip(observed, openings, strict=True):
            if any(
                actual[k] != expected[k]
                for k in ('patch_ids', 'region_ids', 'atom_indices')
            ):
                errors.append(f'{fid} opening support')
            mid = actual['mouth_id']
            if component['family'] not in ('pocket', 'channel'):
                if mid is not None:
                    errors.append(f'{fid} unexpected mouth')
                continue
            children = [r for r in mouths if r['id'] == mid]
            if len(children) != 1:
                errors.append(f'{fid} missing or duplicate mouth')
                continue
            child = children[0]
            if (
                child['parents'] != [fid]
                or child['children']
                or child['source_id'] != expected['external_link_key']
                or child['atoms'] != expected['atom_indices']
                or child['patch_ids'] != expected['patch_ids']
            ):
                errors.append(f'{mid} mouth owner or support')
            expected_children.append(mid)
        if parent['children'] != sorted(expected_children):
            errors.append(f'{fid} child links')
        used.extend(expected_children)
    if Counter(used) != Counter(m['id'] for m in mouths):
        errors.append('unmatched mouth')
    return errors
