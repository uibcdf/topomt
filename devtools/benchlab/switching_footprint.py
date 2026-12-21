"""Check a separator whose intersection changes hull face within the sweep."""

import argparse
from fractions import Fraction as F
from pathlib import Path
from typing import Literal

from devtools.benchlab import displaced_separator as displaced
from devtools.benchlab import overhang_pass as overhang
from devtools.benchlab import spatial_separator as spatial
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.surface_pass import _read
from devtools.reference_validator.model import Atom, Box, Model, point
from topomt.dfnd.core.probe_regions import ProbeAtlas

PROTOCOL = '0c80ab4d6508c9c1c1f20a0a910904fa4a9688b05879df512b2de4af6edcf4ca'
HEIGHTS = (F(1, 4), F(19, 64), F(5, 16), F(21, 64), F(1, 2))
WINDOW = (HEIGHTS[0], HEIGHTS[-1])
ENDS = (F(-7, 16), F(1, 4))
PLANE = spatial.Plane(F(-3, 32), F(1), F(1, 2))


def fixture() -> Model:
    """Build a small wall whose cut hits a box corner during the sweep."""
    _read('switching_footprint_protocol.md', PROTOCOL)
    domain = Box(point((F(-1, 2), F(-1, 4), 0)), point((F(1, 2), F(1, 4), F(3, 4))))
    atoms = [Atom(i, xyz, F(1, 32)) for i, xyz in enumerate(domain.vertices)]
    for y, z in ((F(-1, 4), F(1, 4)), (F(0), F(3, 16)), (F(1, 4), F(1, 4))):
        atoms.append(Atom(len(atoms), point((PLANE.x_at(y, z), y, z)), F(11, 64)))
    return Model(tuple(atoms), F(1, 32), domain, PROTOCOL)


def reference() -> dict:
    """Use independent thin slabs on both sides of the known hull edge."""
    model = fixture()
    width = F(1, 4096)
    corner = (F(-1, 2), F(1, 4))
    zx = (PLANE.offset - corner[0] - PLANE.yaw * corner[1]) / PLANE.lean
    return dict(
        model_sha256=model.digest,
        switch_nm=str(zx),
        corner_nm=list(map(str, (*corner, zx))),
        slabs=[
            displaced._check_volume(
                overhang._span(model, z - width, z + width), ENDS, z
            )
            for z in HEIGHTS
        ],
    )


def observe(ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Infer the plane and check its active faces and section memberships."""
    model = fixture()
    if not isinstance(model.domain, Box) or model.digest != ref['model_sha256']:
        raise ValueError('The reference belongs to another switching wall')
    search = spatial.select(
        model, ENDS, WINDOW, backend=backend, follow_face_switches=True
    )
    (plane,) = [
        p
        for p in search['selected']
        if all(p[k] == v for k, v in PLANE.record().items())
    ]
    footprint = spatial._footprint_bands(model.domain, PLANE, WINDOW)
    if [str(a) for a, _, _, _ in footprint[1:]] != [ref['switch_nm']]:
        raise ArithmeticError('The active sides switched at a different height')
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    circles = spatial._circles(model, PLANE, WINDOW)
    transverse, vertical, _ = PLANE.coordinates()
    registered = []
    for slab in ref['slabs']:
        z = F(slab['height_nm'])
        left, right = next(
            (left.at(z), right.at(z))
            for low, high, left, right in footprint
            if low <= z <= high
        )
        gaps = overhang._gap_witnesses(
            circles, z, left, right, transverse, height_metric2=vertical
        )
        row = spatial._section(model, atlas, ENDS, PLANE, z, gaps)
        if row['connected'] != slab['connected']:
            raise ArithmeticError(
                'The native section differs from the independent slab'
            )
        registered.append(row)
    return dict(plane=plane, search=search, registered=registered)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    ref = reference()
    _write(
        args.output, dict(reference=ref, observation=observe(ref, backend=args.backend))
    )
