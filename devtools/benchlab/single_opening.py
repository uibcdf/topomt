"""Relate continuous escape controls to six strict public DFND queries."""

import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from math import inf, nextafter
from typing import Literal

import molsysmt as msm

import topomt as tpm
from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab import shell_access_volumes as shell
from devtools.benchlab.ball_study import quantity
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.escape_cover import escape_cover
from devtools.benchlab.local_exit_reference import GROOVE, STUDIES, nm
from devtools.benchlab.local_exit_study import _opening_at
from devtools.benchlab.wall_rays import along, check_event, first_event
from devtools.reference_validator.model import Model, decode_point, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import (
    _squared,
    point_is_free,
    segment_is_free,
)
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._anchor import locate_anchor

SHELL = 'shell_with_opening'
WELL = 'blind_well_d6_r6'
ARCHIVE = STUDIES / WELL / 'escape_v1.json.gz'
_BRACKET = (F(0.200974), F('0.201475'))
_INPUTS = {
    SHELL: '3a62da60d3812707f254d7a393f61e9f2f241fa103a9a546afa2d12d1d2b4b77',
    WELL: '3d7f6095c8e0781632df4d61acc0b9d953d3dc3498ca875a7c7c6c9d6515d099',
    GROOVE: '0675a5d05ecb77096eca67375344339e5ca873aa9e86da5c01adcd6fcd70f78c',
}


def _reference(case):
    if case == SHELL:
        large, cover, receipt = shell.read_model_and_cover()
        spec = json.loads((shell.STUDY / 'protocol.json').read_bytes())
        small = Model.from_record(shell._profile('profile_0', spec)[0])
        if small.source_sha256 != _INPUTS[SHELL]:
            raise ValueError('Changed shell input')
        shell.shell_path(replace(small, probe=_BRACKET[0]), cover)
        shell.sealed_interval(large, cover, _BRACKET[1], large.probe, receipt)
        return [small, large], {'origin': point((0, 0, 0))}

    source = STUDIES / case / 'reference_v1.json'
    if sha256(source.read_bytes()).hexdigest() != _INPUTS[case]:
        raise ValueError('Changed reference receipt')
    record = catalog.read_reference(case)
    models = [
        catalog_hull_model(catalog.PDBS[case], record, p) for p in record['profiles']
    ]
    if case == GROOVE:
        return models, {'midpoint': point((0, 0, nm(5.5)))}
    stations = {'axis': point((0, 0, nm(6.4)))}
    for region in record['profiles'][1]['regions']:
        label = region['region_id']
        start = decode_point(region['representative_nm'])
        stations[label] = start
        # The archived representatives lie exactly on the hull. Also follow
        # the midpoint of each inward run to the first atom at 2.2 angstroms.
        down = point((0, 0, -1))
        event = first_event(models[1], start, down, F(10))
        check_event(models[1], start, down, event, bits=64, limit=F(10))
        inside = along(start, down, F(event['distance_nm'][0]) / 2)
        if event['kind'] != 'wall' or not segment_is_free(models[1], start, inside):
            raise ValueError('Missing inward segment in the larger well')
        stations[label + ' inside'] = inside
    return models, stations


def _fit(model, position):
    (radius,) = {a.radius for a in model.atoms}
    distance = _sqrt(min(_squared(position, a.center) for a in model.atoms), 64)
    return [str(distance.lower - radius), str(distance.upper - radius)]


def _shell_result(model, backend):
    # Receive the original carbon subset with its parent atom indices.
    folder = STUDIES / 'closed_shell/artifacts/closed_shell_v1'
    source = json.loads((folder / 'input.json').read_bytes())
    raw = (shell.ARTIFACTS / 'shell_with_opening_v1/input.json').read_bytes()
    if sha256(raw).hexdigest() != _INPUTS[SHELL]:
        raise ValueError('Changed shell selection')
    ids = json.loads(raw)['derivation']['parent_atom_indices']
    system = msm.convert(str(folder / 'input.pdb'), to_form='molsysmt.MolSys')
    msm.set(
        system, coordinates=quantity(source['coordinates'], 'coordinates', 'nm')[None]
    )
    topo = tpm.get_topography(
        system,
        method='dfnd',
        selection=ids,
        probe_radius=puw.quantity(float(model.probe), 'nm'),
        min_size=0,
        connectivity_policy='shared_faces',
        backend=backend,
        workers=1,
    )
    public = catalog._received_model(topo.dfnd, model.source_sha256)
    expected = [
        (i, a.center, F(nextafter(float(a.radius), inf)))
        for i, a in zip(ids, model.atoms, strict=True)
    ]
    if (
        public.probe != model.probe
        or [(a.source_id, a.center, a.radius) for a in public.atoms] != expected
    ):
        raise ValueError('Unexpected molecular shell geometry or source IDs')
    catalog._check_public(topo, topo.dfnd.dfn.region_graph)
    return topo


def _station(model, position, profiles, locate, enclosed):
    found = locate(position)
    fits = point_is_free(model, position)
    expected = ('enclosed' if enclosed else 'open') if fits else 'excluded'
    if found['access'] != expected or found['anchor_nm'] != list(map(str, position)):
        raise ValueError('Fixed station differs from the independent control')
    result = dict(
        nm=found['anchor_nm'],
        hull=found['hull'],
        access=expected,
        rays={},
        feature_id=None,
    )
    if not fits:
        return result

    parent = profiles[found['component_id']]
    if (
        set(parent['openings']) != {o['id'] for o in found['openings']}
        or not set(found['region_ids']) <= parent['regions'].keys()
    ):
        raise ValueError('Point location and public support disagree')
    result.update(feature_id=parent['feature_id'], region_ids=found['region_ids'])
    for axis, label in enumerate('xyz'):
        for sign, name in [(1, '+'), (-1, '-')]:
            direction = point([sign if i == axis else 0 for i in range(3)])
            event = first_event(model, position, direction, F(10))
            check_event(model, position, direction, event, bits=64, limit=F(10))
            if event['kind'] == 'range':
                raise ValueError('Incomplete wall survey')
            if event['kind'] == 'hull':
                endpoint = along(position, direction, F(event['distance_nm'][0]))
                oid = _opening_at(locate(endpoint))
                event['mouth_id'] = parent['openings'][oid]['mouth_id']
            result['rays'][name + label] = event
    return result


def _observe(case, index, model, stations, backend):
    if case == SHELL:
        topo = _shell_result(model, backend)
    else:
        record = catalog.read_reference(case)
        profile = record['profiles'][index]
        topo = catalog.run(case, profile['probe_angstroms'], backend=backend)
        catalog.inspect(topo, record, profile)
    parents = []
    profiles = {}
    for feature in topo.values():
        if feature.feature_type == 'mouth':
            continue
        p = topo.get_feature_depth_profile(feature.feature_id)
        profiles[p['component_id']] = p
        parents.append(
            dict(
                feature_id=feature.feature_id,
                type=feature.feature_type,
                component_id=p['component_id'],
                mouths=[o['mouth_id'] for o in p['openings'].values()],
                region_count=len(p['regions']),
                max_hops=p['max_depth_hops'],
                deepest=p['deepest_region_ids'],
            )
        )

    def locate(position):
        return locate_anchor(
            topo.dfnd, puw.quantity(list(position), 'nm'), backend=backend
        )

    rows = {
        label: _station(model, xyz, profiles, locate, case == SHELL and index == 1)
        for label, xyz in stations.items()
    }
    reached = {r['feature_id'] for r in rows.values() if r['feature_id'] is not None}
    if reached != {p['feature_id'] for p in parents}:
        raise ValueError('Missing a registered parent at the selected stations')
    return dict(
        probe_nm=str(model.probe),
        model_sha256=model.digest,
        parents=parents,
        stations=rows,
    )


@attributed('dfnd')
def replay(case: str, *, backend: Literal['python', 'rust'] = 'python') -> dict:
    """Replay a pair of strict endpoint observations and a clearance cover.

    Parameters
    ----------
    case, backend
        Frozen shell, well or groove and strict DFN implementation.

    Returns
    -------
    dict
        Reference identities, proof counts, first contacts in nm and the
        registered features reached at the same positions across sizes.

    Raises
    ------
    ValueError
        A case, geometry, position or source mapping differs.
    """
    if case not in _INPUTS:
        raise ValueError('Unknown single-opening control')
    models, stations = _reference(case)
    small, large = models
    if small.atoms != large.atoms or not small.probe < large.probe:
        raise ValueError('Expected one fixed geometry with increasing probe size')
    cover = escape_cover(small)
    fit = {k: _fit(small, p) for k, p in stations.items()}
    if case == SHELL:
        escape = {'origin': list(map(str, _BRACKET))}
    elif cover['status'] == 'no_trapping' and all(
        point_is_free(small, p) for p in stations.values()
    ):
        escape = fit.copy()
    else:
        escape = None
    return dict(
        source_sha256=_INPUTS[case],
        cover=cover,
        fit_nm=fit,
        escape_nm=escape,
        profiles=[
            _observe(case, i, m, stations, backend) for i, m in enumerate(models)
        ],
    )


if __name__ == '__main__':
    study = {case: replay(case) for case in _INPUTS}
    ARCHIVE.write_bytes(
        gzip.compress(json.dumps(study, sort_keys=True).encode(), mtime=0)
    )
