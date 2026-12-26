"""Replay exact local wet-wall registration and its exclusion controls."""

import argparse
import json
from dataclasses import asdict
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.shore_bounds import _bound_shore
from devtools.reference_validator.model import Model, Tetrahedron, point
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
    segment_is_free,
)


def _five_site_model(atom_radius, probe):
    xyz = [
        point(tuple(F(v, 16) for v in row))
        for row in ((3, 4, 0), (3, -4, 0), (-5, 0, 0), (0, 0, 12), (0, 0, -3))
    ]
    wet = Tetrahedron(tuple(xyz[:4]))
    return Model.from_spheres(xyz, [atom_radius / 16] * 5, probe / 16, domain=wet)


def _remote_model():
    xyz = [(-1, 0, 0), (0, 2, 0), (1, 0, 0), (0, -1, 0), (0, 0, 2), (0, 0, -2)]
    wet = Tetrahedron(tuple(point(xyz[i]) for i in (0, 1, 2, 4)))
    return Model.from_spheres(
        xyz, [F(1, 4)] * 3 + [F(3, 8), F(13, 8), F(1, 4)], F(1, 2), domain=wet
    )


def _selection(model, face_atoms):
    topo = _capture(model)
    (fid,) = [key for key in topo if topo[key].feature_type != 'mouth']
    contacts = topo.get_feature_face_contacts(fid)
    (pid,) = [
        i
        for i, piece in contacts['pieces'].items()
        if piece['kind'] == 'shore' and piece['sides'][0]['atom_indices'] == face_atoms
    ]
    local = topo.get_feature_local_beaches(fid, piece_id=pid)['shores'][pid]
    (rid,) = local['regions']
    return topo, fid, dict(piece_id=pid, region_id=rid), local['regions'][rid]['status']


def _check_disk(model, contact, wet, dry):
    x, q, y = contact.probe_center_nm, contact.shore_point_nm, contact.past_beach_nm
    if not (
        point_is_free(model, x)
        and contains(wet, x)
        and contains(wet, q)
        and contains(dry, q)
        and q[2] == 0
        and contains(dry, y)
        and not contains(wet, y)
        and _squared(x, y) < model.probe**2
    ):
        raise ValueError('The exact placement and its dry incidence disagree')
    # The three support lines of this triangle give an independent disk check.
    bounds = (
        (F(3, 16) - q[0]) ** 2,
        (q[0] + 2 * q[1] + F(5, 16)) ** 2 / 5,
        (q[0] - 2 * q[1] + F(5, 16)) ** 2 / 5,
    )
    d2, r2 = _squared(x, q), contact.radius_squared_nm2
    slack = model.probe**2 - d2 - r2
    if not (0 < r2 < min(bounds) and slack > 0 and slack**2 > 4 * d2 * r2):
        raise ValueError('The proposed disk does not certify positive local reach')


def _case(name, model, face, dry_tip, anchor, expected):
    xyz = [a.center for a in model.atoms]
    polygon = [xyz[i] for i in face]
    dry = Tetrahedron((*polygon, xyz[dry_tip]))
    reference = _bound_shore(model, model.domain, dry, polygon, {0: anchor})[0]
    topo, fid, ids, status = _selection(model, face)
    if status != expected or reference['status'] != expected:
        raise ValueError(f'Unexpected local reach on {name}')
    record = dict(
        name=name,
        model_sha256=model.source_sha256,
        centers_nm=[list(map(str, a.center)) for a in model.atoms],
        radii_nm=[str(a.radius) for a in model.atoms],
        probe_nm=str(model.probe),
        shore_atom_indices=face,
        local_status=status,
        reference_status=reference['status'],
        contact=None,
    )
    if status == 'reached':
        contact = topo.register_wet_wall_contact(fid, **ids)
        _check_disk(model, contact, model.domain, dry)
        evidence = asdict(contact)
        # The exact model digest identifies this replay. Keep occurrence IDs
        # and optional session attribution with the live result.
        del evidence['attribution_json'], evidence['source_attribution_json']
        for field in ('feature_support', 'support'):
            del evidence[field]['context']['source_id']
        record['contact'] = json.loads(json.dumps(evidence, default=str))
    else:
        try:
            topo.register_wet_wall_contact(fid, **ids)
        except ValueError as error:
            if status not in str(error):
                raise
        else:
            raise ValueError(f'Unexpected registration on {name}')
    if name == 'remote_only':
        whole = model.with_center_hull()
        port = point((0, 1, 0))
        center = point((0, F(1, 8), -F(1, 4)))
        # The remote certificate is an explicit free path and body placement.
        if not (
            segment_is_free(whole, anchor, port)
            and segment_is_free(whole, port, center)
            and _squared(center, point((0, 0, F(1, 8)))) < model.probe**2
            and _squared(center, point((0, -F(1, 16), F(1, 8)))) < model.probe**2
        ):
            raise ValueError('The reference remote placement is inaccessible')
        shore = topo.get_feature_shore_reach(fid, piece_id=ids['piece_id'])['shores'][
            ids['piece_id']
        ]
        if shore['status'] != 'reached':
            raise ValueError('The component missed the certified remote placement')
        record['component_status'] = shore['status']
    return record


def study() -> dict:
    """Return the exact controls and captured wet–dry incidence."""
    anchor = point((0, 0, F(79, 256)))
    return {
        'cases': [
            _case(name, _five_site_model(atom, probe), [0, 1, 2], 4, anchor, name)
            for name, atom, probe in (
                ('reached', F(2), F(5)),
                ('threshold', F(5, 2), F(15, 4)),
                ('gap', F(5, 2), F(31, 8)),
            )
        ]
        + [
            _case(
                'remote_only',
                _remote_model(),
                [0, 2, 4],
                3,
                point((0, 1, F(1, 16))),
                'gap',
            )
        ]
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, study())
