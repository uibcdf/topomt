"""Measure first access to fixed spatial sections from each of two entrances."""

from fractions import Fraction
from typing import Any, Literal

from devtools.benchlab.probe_access_volumes import (
    VolumeCut,
    access_gain,
    measure_cut,
    native_data,
)
from devtools.benchlab.probe_radius_tree import access_bracket, probe_radius_tree
from devtools.benchlab.unequal_necks import (
    INPUT_DIGEST,
    _bounds,
    _slabs,
    model_at,
    read_input,
)
from devtools.reference_validator.volume_request import VolumeRequest
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed


def _first_access(tree, profiles, section, end):
    passing, failing = [], []
    for row in profiles:
        lo, hi = map(Fraction, row['sections'][section][end])
        if lo > 0:
            passing.append(row['probe_radius_nm'])
        elif hi == 0:
            failing.append(row['probe_radius_nm'])
        else:
            raise ValueError('Section access unresolved at the retained precision')
    found = [max(passing, default=None), min(failing, default=None)]
    # Each free slab in this particular model is connected and contains its
    # witness. That makes an anchor an independent check on the volume bracket.
    bracket = access_bracket(tree, section, mouth_point=end)
    endpoints = [
        bracket[k]['probe_radius_nm'] if bracket[k] else None
        for k in ('largest_passing', 'smallest_failing')
    ]
    if bracket['unresolved_radii_nm'] or found != endpoints:
        raise ValueError('Section volume and its free witness disagree on first access')
    return found


def _checked_bounds(interval, request):
    bounds = _bounds(interval.lower, interval.upper)
    if not request.satisfied(*map(Fraction, bounds)):
        raise ValueError('Stored volume interval misses requested precision')
    return bounds


def _entrance_gains(tree, previous, current, mouths, request):
    changes = {}
    for end in mouths:
        gain = access_gain(tree, previous, current, mouth_point=end)
        if gain['status'] != 'resolved':
            raise ValueError('Section gain lacks a witnessed branch inclusion')
        changes[end] = {
            key: _checked_bounds(gain[key], request)
            for key in ('newly_habitable', 'newly_connected')
        }
    return changes


@attributed('dfnd')
def observe(*, backend: Literal['python', 'rust'] = 'python') -> dict[str, Any]:
    """Measure volume and access gains in four slabs for each fixed hull entrance.

    Parameters
    ----------
    backend
        Strict DFND implementation used for component and mouth assignment.

    Returns
    -------
    dict
        Physical witnesses, outward volume bounds in nm³ and first-access
        brackets in nm. A missing upper endpoint denotes access at the largest probe.

    Raises
    ------
    ValueError
        Insufficient precision, an unresolved inclusion or inconsistent access.
    """
    source = read_input()
    radii = source['probe_radii_nm']
    base = native_data(model_at(radii[0]), backend=backend)
    anchors = {
        row['name']: puw.quantity(row['anchor_nm'], 'nm') for row in source['sections']
    }
    mouths = {end: puw.quantity(p, 'nm') for end, p in source['mouth_points'].items()}
    tree = probe_radius_tree(
        base,
        puw.quantity(radii, 'nm'),
        anchors=anchors,
        mouth_points=mouths,
        backend=backend,
    )
    request = VolumeRequest(relative=Fraction(source['requested_relative_width']))
    profiles, gains = [], []
    previous: dict[str, VolumeCut] = {}
    for level in tree['levels']:
        probe = level['probe_radius_nm']
        model = model_at(probe)
        data = (
            base
            if probe == radii[0]
            else base.at_probe(puw.quantity(probe, 'nm'), backend=backend)
        )
        sections, changes, current = {}, {}, {}
        for name, slab in _slabs(model, source).items():
            cut = measure_cut(data, model, section=slab, backend=backend)
            if cut.result_key != level['result_key']:
                raise ValueError('Volume and mouth witnesses belong to different cuts')
            current[name] = cut
            values = {'fit': cut.fit}
            for end, p in level['mouth_points'].items():
                cid = p['component_id']
                if p['opening_id'] is None or p[
                    'opening_id'
                ] not in cut.opening_ids.get(cid, ()):
                    raise ValueError('The fixed end lacks its full-hull opening')
                values[end] = cut.by_region[cid]
            sections[name] = {k: _checked_bounds(v, request) for k, v in values.items()}
            if previous:
                changes[name] = _entrance_gains(
                    tree, previous[name], cut, mouths, request
                )
        profiles.append(
            dict(
                probe_radius_nm=probe,
                model_sha256=model.digest,
                result_key=level['result_key'],
                n_regions=len(level['regions']),
                n_openings=len(level['openings']),
                ends={
                    e: dict(opening=p['opening_id'], region=p['component_id'])
                    for e, p in level['mouth_points'].items()
                },
                anchor_regions={
                    s: p['component_id'] for s, p in level['anchors'].items()
                },
                sections=sections,
            )
        )
        if changes:
            gains.append(changes)
        previous = current
    return dict(
        schema='topomt.benchlab.unequal-necks-dfnd/1',
        input_sha256=INPUT_DIGEST,
        backend=backend,
        volume_unit='nm**3',
        profiles=profiles,
        gains=gains,
        first_access={
            s: {e: _first_access(tree, profiles, s, e) for e in mouths} for s in anchors
        },
    )
