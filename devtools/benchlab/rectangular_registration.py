"""Compare strict DFND and registered children with the reserved tube measurements."""

import argparse
import pickle
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from math import inf, nextafter
from pathlib import Path
from unittest.mock import patch

from devtools.benchlab import chamber_atom_roles as roles
from devtools.benchlab import rectangular_throats as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _capture, _state
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.rust_clipping import _load_extension
from devtools.reference_validator.model import Box
from devtools.reference_validator.verify.geometry import point_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd import region_graph
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.feature_section_partition import _feature_section_partition

REFERENCE = '9a7fa424f85870f98c9999e5f62ebe716c662cd67cff8b0de0235428d106d152'


def references() -> dict:
    """Recover the independent volumes, areas and complete ownership profiles."""
    record = _read(study.CASE / 'rectangular_throats_reference_v1.json.gz', REFERENCE)
    if record['protocol_sha256'] != study.PROTOCOL:
        raise ValueError('Wrong rectangular tube protocol')
    return record['cases']


def checked_bounds(native: list | tuple, expected: list, digits: int) -> list[str]:
    """Require overlapping, positive intervals within the target absolute width."""
    a, b = map(F, native)
    c, d = map(F, expected)
    if min(a, c) <= 0 or max(a, c) > min(b, d) or max(b - a, d - c) > F(1, 10**digits):
        raise ArithmeticError('The native and reference bounds disagree')
    return [str(a), str(b)]


def _values(pair, unit):
    return [F(puw.get_value(v, to_unit=unit)) for v in pair]


def _ownership(topo, parents, anchors, reference, backend):
    graph = topo.dfnd.dfn.region_graph
    hits = {
        k: locate_anchor(topo.dfnd, puw.quantity(list(p), 'nm'), backend=backend)
        for k, p in anchors.items()
    }
    active = {n for room in reference for n in room['cores'] + room['outlets']}
    if active != {n for n, h in hits.items() if h['fit'] == 'free'}:
        raise ArithmeticError('DFND and the checker disagree on anchor fit')
    by_owner = {frozenset(f.region_ids): f for f in parents}
    ids = []
    types = []
    for room in reference:
        names = room['cores'] + room['outlets']
        (owner,) = {hits[n]['component_id'] for n in names}
        comp = graph['components'][owner - 1]
        parent = by_owner[frozenset(comp['region_ids'])]
        openings = [_opening(graph, hits[n]) for n in room['outlets']]
        if None in openings:
            raise ArithmeticError('A terminal witness lost its opening')
        expected = {frozenset(graph['openings'][i - 1]['patch_ids']) for i in openings}
        mouths = topo.children_of(parent.feature_id)
        if (
            sorted(openings) != sorted(comp['opening_ids'])
            or len(mouths) != len(openings)
            or {frozenset(m.patch_ids) for m in mouths} != expected
            or parent.feature_type != ('void', 'pocket', 'channel')[len(openings)]
        ):
            raise ArithmeticError('The exterior incidence or projected family changed')
        ids.append(owner)
        types.append(parent.feature_type)
    if (
        len(set(ids)) != len(reference)
        or len(ids) != len(parents)
        or len(ids) != len(graph['components'])
    ):
        raise ArithmeticError('The independent regions did not match DFND one to one')
    return types, hits


def _throats(topo, parent, backend, source, ref, capacity):
    rows = []
    for throat, portal in zip(capacity['throats'], ref['portals'], strict=True):
        x = F(portal['x_nm'])
        limit = F(portal['closure_nm'])
        low, high = throat['passing_probe_nm'], throat['failing_probe_nm']
        # The outward upper bound can put the failing probe one step above
        # exact contact. The separate sweep always tests contact itself.
        if (
            tuple(map(F, throat['position_nm'])) != (x, 0, 0)
            or set(throat['atom_indices'])
            != {a.source_id for a in source.atoms if a.center[0] == x}
            or low != nextafter(float(limit), -inf)
            or high not in (float(limit), nextafter(float(limit), inf))
            or throat['status'] != 'verified'
            or throat['passing']['route'] is None
            or throat['failing']['route'] is not None
        ):
            raise ArithmeticError(
                'Unexpected location, atoms or strict throat transition'
            )
        checked_bounds(throat['capacity_interval_nm'], [limit, limit], 12)
        section = _feature_section_partition(
            topo.dfnd,
            parent,
            puw.quantity([x, 0, 0], 'nm'),
            (1, 0, 0),
            include_volumes=False,
            include_portal_area=True,
            backend=backend,
        )
        if section['status'] != 'separating':
            raise ArithmeticError('A certified throat must separate this tube')
        (opening,) = section['portals'].values()
        area = checked_bounds(
            _values(opening['area_interval'], 'nm**2'), portal['area_nm2'], 12
        )
        rows.append(
            dict(
                x_nm=str(x),
                passing_nm=low,
                failing_nm=high,
                area_nm2=area,
                atoms=throat['atom_indices'],
            )
        )
    return rows


def _volumes(topo, fid, capacity, ref):
    sections = [
        (puw.quantity(list(map(F, t['position_nm'])), 'nm'), (1, 0, 0))
        for t in capacity['throats']
    ]
    joint = topo.get_feature_joint_partition(fid, sections, include_volumes=True)
    west, east = capacity['opening_ids']
    by_end = {tuple(row['opening_ids']): row for row in joint['remaining_components']}
    order = [(west,), (east,)] if len(sections) == 1 else [(west,), (), (east,)]
    if (
        joint['status'] != 'separating'
        or len(joint['remaining_components']) != len(order)
        or len(joint['blocked_portals']) != len(sections)
    ):
        raise ArithmeticError('Unexpected joint partition of the channel')
    volumes = [
        checked_bounds(
            _values(by_end[key]['volume_interval'], 'nm**3'), part['volume_nm3'], 9
        )
        for key, part in zip(order, ref['parts'], strict=True)
    ]
    total = [sum(map(F, col)) for col in zip(*volumes, strict=True)]
    checked_bounds(
        _values(topo.get_feature_center_volume(fid)['interval'], 'nm**3'), total, 9
    )
    return volumes, sections


def _register(topo, parent, backend, source, ref, volumes):
    fid = parent.feature_id
    cut = F(ref['portals'][0]['x_nm'])
    left, right = topo.register_axial_chambers(fid, backend=backend)
    links = topo.get_part_of_relations(fid)
    if left == right or len(links) != 2 or len({r.portal_id for r in links}) != 1:
        raise ArithmeticError('Expected two children sharing one portal')
    # Round-trip only the trusted, in-memory capture made by this study.
    saved = pickle.dumps(topo)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        restored = pickle.loads(saved)
        if (
            restored.get_part_of_relations(fid) != links
            or restored.to_records() != topo.to_records()
        ):
            raise ArithmeticError(
                'The restored registry differs from the saved channel'
            )
        if restored.register_axial_chambers(fid, backend=backend) != (left, right):
            raise ArithmeticError('The restored channel changed its children')
    lo, hi = source.domain.lower, source.domain.upper
    boxes = [Box(lo, (cut, *hi[1:])), Box((cut, *lo[1:]), hi)]
    children = []
    for i, (child, box, sign) in enumerate(
        zip((left, right), boxes, (-1, 1), strict=True)
    ):
        (link,) = restored.get_part_of_relations(child)
        end = lo[0] if sign < 0 else hi[0]
        mouth = restored[link.mouth_id]
        if (
            link not in links
            or link.kind != 'part_of'
            or link.parent_id != fid
            or restored[child].feature_type != 'chamber'
            or link.child_support != restored.get_feature_spatial_support(child)
            or link.parent_support != restored.get_feature_spatial_support(fid)
            or link.mouth_support
            != restored.get_feature_spatial_support(mouth.feature_id)
            or set(mouth.atom_indices)
            != {a.source_id for a in source.atoms if a.center[0] == end}
        ):
            raise ArithmeticError(
                'Invalid chamber, parent or terminal mouth on readback'
            )
        checked_bounds(link.volume_interval_nm3, ref['parts'][i]['volume_nm3'], 9)
        checked_bounds(link.volume_interval_nm3, volumes[i], 9)
        checked_bounds(link.portal_area_interval_nm2, ref['portals'][0]['area_nm2'], 12)
        contacts = restored.get_feature_atom_contacts(child)
        record = roles._chamber(
            source, roles._reference(source, box), contacts, sign, cut
        )
        record.update(
            portal_id=link.portal_id, opening_id=link.opening_id, side=link.side
        )
        children.append(record)
    return children


def _middle(topo, parent, backend, sections, volumes):
    fid = parent.feature_id
    before = topo.to_records()
    try:
        topo.register_axial_chambers(fid, backend=backend)
    except ValueError as exc:
        if 'requires_one_axial_throat' not in str(exc):
            raise
    else:
        raise ArithmeticError('A two-throat tube cannot admit a single chamber pair')
    middle = topo.evaluate_feature_chamber(
        fid, puw.quantity([0, 0, 0], 'nm'), {'both': sections}, include_volumes=True
    )
    if (
        topo.get_part_of_relations(fid)
        or topo.to_records() != before
        or middle['extent_status'] != 'single_extent'
        or len(middle['alternatives']['both']['arms']) != 2
    ):
        raise ArithmeticError('A middle extent must remain on the original channel')
    (extent,) = middle['extents']
    return checked_bounds(_values(extent['volume_interval'], 'nm**3'), volumes[1], 9)


def evaluate(case: str, backend: str) -> dict:
    """Verify one profile, then exercise registration on its initial capture."""
    ref = references()[case]
    source = study.model(case)
    if ref['model_sha256'] != source.digest:
        raise ValueError('The source differs from the frozen geometry')

    def observe(row):
        model = replace(source, probe=F(row['probe_nm']))
        topo, raw, parents, _ = _capture(model, backend)
        _check_model(topo.dfnd, model)
        types, hits = _ownership(
            topo, parents, study._anchors(case), row['rooms'], backend
        )
        observed = dict(probe_nm=row['probe_nm'], types=types, state=_state(topo, raw))
        if 'middle' in hits:
            midpoint = locate_anchor(
                topo.dfnd, puw.quantity([0, 0, 0], 'nm'), backend=backend
            )
            if (midpoint['fit'] == 'free') != point_is_free(model, study._position(0)):
                raise ArithmeticError(
                    'The midpoint fit differs from the all-atom check'
                )
            observed.update(
                midpoint_fit=midpoint['fit'], middle_fit=hits['middle']['fit']
            )
        return observed, topo, raw, parents

    start, *later = ref['sweep']
    if F(start['probe_nm']) != source.probe:
        raise ValueError('The sweep must start at the capture probe')
    first, topo, raw, (parent,) = observe(start)
    sweep = [first, *(observe(row)[0] for row in later)]
    fid = parent.feature_id
    axis = topo.get_feature_axial_throat(fid)
    capacity = topo.get_feature_axial_capacity(
        fid, backend=backend, include_chambers=True
    )
    if capacity['status'] != 'resolved' or len(capacity['cores']) != len(ref['parts']):
        raise ArithmeticError('The axial capacity cores did not survive')
    minimum = min(F(p['closure_nm']) for p in ref['portals'])
    limiting = [p['x_nm'] for p in ref['portals'] if F(p['closure_nm']) == minimum]
    if axis['status'] != ('located' if len(limiting) == 1 else 'ambiguous') or axis[
        'candidates_nm'
    ] != [[x, '0', '0'] for x in limiting]:
        raise ArithmeticError('The limiting chord sections disagree with the rings')
    throats = _throats(topo, parent, backend, source, ref, capacity)
    volumes, sections = _volumes(topo, fid, capacity, ref)
    result = dict(
        sweep=sweep,
        channel_id=fid,
        axis_status=axis['status'],
        limiting_x_nm=limiting,
        core_joins=[c['first_join_throat_indices'] for c in capacity['cores']],
        throats=throats,
        volumes_nm3=volumes,
        reason=capacity['chambers']['reason'],
        children=[],
    )
    if len(throats) == 1:
        result['children'] = _register(topo, parent, backend, source, ref, volumes)
    else:
        result['center_nm3'] = _middle(topo, parent, backend, sections, volumes)
        checked_bounds(result['center_nm3'], ref['parts'][1]['volume_nm3'], 9)
    if _state(topo, raw) != sweep[0]['state']:
        raise ArithmeticError('The capture changed during registration')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    cases = {name: evaluate(name, 'python') for name in study.RINGS}
    extension = _load_extension(args.rust_library)
    with patch.object(region_graph, '_load_installed_extension', lambda: extension):
        for name, expected in cases.items():
            if evaluate(name, 'rust') != expected:
                raise ArithmeticError(f'Backend disagreement on {name}')
    _write(
        args.output,
        dict(
            reference_sha256=REFERENCE,
            cases=cases,
            backends=['python', 'rust'],
            rust_sha256=sha256(args.rust_library.read_bytes()).hexdigest(),
        ),
    )
