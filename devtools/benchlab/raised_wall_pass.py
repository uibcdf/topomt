"""Find a wall pass by tracking the two strict pieces of a horizontal section."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from typing import Literal

from devtools.benchlab import surface_pass as base
from devtools.benchlab import surface_wall_sweep as sweep
from devtools.benchlab.aperture import Sections
from devtools.benchlab.corridor_path import trace
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import native_result
from devtools.benchlab.shape_study import locate
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _exact, _Interval, _sqrt
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.probe_regions import ProbeAtlas, dot, sub
from topomt.dfnd.data import DFNDData

INPUT = '28af624296eb88445ac43e90ebbeac330c94d551850b27015ae5f608ab1d944a'
PROTOCOL = '886848c9e078896adf69605d662c34f1a8bdd0b74a2ca434ab899dfb90741300'
REFERENCE = '0c3dfcaba97549871ccde867002332fa9d5f1b4e30637d2024d89977ab366c45'


def fixture() -> tuple[Model, dict]:
    """Raise one site while preserving the asymmetric floor, hull and radii."""
    model, original, _ = sweep.fixture('asymmetric')
    raw = json.loads(base._read('raised_wall_input_v1.json', INPUT))
    base._read('raised_wall_protocol.md', PROTOCOL)
    if raw['base_input_sha256'] != model.source_sha256:
        raise ValueError('The raised wall depends on the frozen asymmetric floor')
    unit = F(original['lattice_unit_nm'])
    site = point([unit * F(x) for x in raw['raised_site_lattice_units']])
    (center,) = [a for a in model.atoms if a.center == site]
    rise = unit * F(raw['rise_lattice_units'])
    raised = replace(center, center=point((*site[:2], site[2] + rise)))
    atoms = tuple(raised if a == center else a for a in model.atoms)
    if not set(model.domain.vertices) <= {a.center for a in atoms}:
        raise ValueError('The raised site must preserve the center hull')
    changed = replace(model, atoms=atoms, source_sha256=INPUT)
    return changed, dict(
        unit_nm=unit,
        rise_nm=rise,
        search_nm=tuple(unit * F(h) for h in raw['search_heights_lattice_units']),
        max_bracket_width_nm=F(raw['max_bracket_width_nm']),
        caps_nm=[unit * F(h) for h in raw['reference_caps_lattice_units']],
    )


def _section(model, atlas, height):
    lo, hi = model.domain.lower, model.domain.upper
    corners = [
        (x, y, height)
        for x, y in ((lo[0], lo[1]), (hi[0], lo[1]), (hi[0], hi[1]), (lo[0], hi[1]))
    ]
    return atlas.polygon(tuple(point([v * atlas.scale for v in p]) for p in corners))


def _on_slice(model, atlas, support, positions, height):
    owners = []
    for x, y in positions:
        p = point((x, y, height))
        if not point_is_free(model, p):
            raise ArithmeticError('Expected a free witness in the horizontal section')
        witness = support.locate_free(tuple(v * atlas.scale for v in p))
        owners.append(support.pieces.index(witness))
    return owners


def _bracket(model, atlas, search, max_width):
    low, high = search
    domain = model.domain
    if (
        not isinstance(domain, Box)
        or not domain.lower[2] <= low < high <= domain.upper[2]
        or max_width <= 0
        or any(low < a.center[2] <= high + a.radius + model.probe for a in model.atoms)
    ):
        raise ValueError(
            'The search needs a rectangular monotone window below the roof'
        )
    below = Sections(model).cut(point((0, 0, low)), point((0, 0, 1)))
    parts = sorted(below.parts, key=lambda part: (-part.area.lower, part.witness))
    selected, other = parts[:2], parts[2:]
    if len(selected) != 2 or any(p.area.upper >= selected[1].area.lower for p in other):
        raise ValueError('The lower cut needs two unambiguously largest pieces')
    seeds = [part.witness[:2] for part in selected]
    if (
        len(set(_on_slice(model, atlas, _section(model, atlas, high), seeds, high)))
        != 1
    ):
        raise ValueError('The upper search section must connect the two pieces')
    while high - low > max_width:
        middle = (low + high) / 2
        if (
            len(
                set(
                    _on_slice(
                        model, atlas, _section(model, atlas, middle), seeds, middle
                    )
                )
            )
            == 1
        ):
            high = middle
        else:
            low = middle
    return seeds, low, high, _enclosure([part.area for part in parts])


def _upper_seam(a: Atom, b: Atom, probe: F) -> tuple[_Interval, ...] | None:
    """Enclose the upper extremum of the intersection circle of two spheres."""
    axis = sub(b.center, a.center)
    distance2 = dot(axis, axis)
    if not distance2:
        return None
    ra2, rb2 = (a.radius + probe) ** 2, (b.radius + probe) ** 2
    t = (ra2 - rb2 + distance2) / (2 * distance2)
    circle2 = ra2 - t**2 * distance2
    vertical_in_plane = tuple(
        F(k == 2) - axis[k] * axis[2] / distance2 for k in range(3)
    )
    norm2 = dot(vertical_in_plane, vertical_in_plane)
    if circle2 <= 0 or not norm2:
        return None
    arm = _sqrt(circle2 / norm2, 128)
    return tuple(
        _exact(c + t * d) + _exact(v) * arm
        for c, d, v in zip(a.center, axis, vertical_in_plane, strict=True)
    )


def _candidates(model, low, high):
    domain = model.domain
    for a, b in combinations(model.atoms, 2):
        xyz = _upper_seam(a, b, model.probe)
        if xyz is None or xyz[2].upper < low or xyz[2].lower > high:
            continue
        if not all(
            lo <= p.lower <= p.upper <= hi
            for lo, hi, p in zip(domain.lower, domain.upper, xyz, strict=True)
        ):
            continue
        if xyz[2].lower <= max(a.center[2], b.center[2]):
            continue
        axis = sub(b.center, a.center)[:2]
        position = sum(
            (
                (p - _exact(c)) * _exact(d)
                for p, c, d in zip(xyz[:2], a.center[:2], axis, strict=True)
            ),
            _exact(0),
        )
        if not 0 < position.lower <= position.upper < sum(d * d for d in axis):
            continue
        if any(
            sum(
                (
                    (v - _exact(x)).square()
                    for v, x in zip(xyz, site.center, strict=True)
                ),
                _exact(0),
            ).lower
            <= (site.radius + model.probe) ** 2
            for site in model.atoms
            if site not in (a, b)
        ):
            continue
        yield (a, b), xyz


def _bridge(model, atlas, seeds, atoms, xyz, low, high):
    # Steps across the local gap are horizontal and normal to the line of sites.
    # The dyadic midpoint of the algebraic enclosure proposes a rational witness.
    a, b = atoms
    axis = sub(b.center, a.center)[:2]
    grid = 2**64
    mid = tuple(F(round((p.lower + p.upper) * grid / 2), grid) for p in xyz[:2])
    span = (min(a.radius, b.radius) + model.probe) / (8 * max(map(abs, axis)))
    offset = (-span * axis[1], span * axis[0])
    xy = [
        tuple(p + sign * d for p, d in zip(mid, offset, strict=True))
        for sign in (-1, 1)
    ]
    below = [point((*p, low)) for p in xy]
    above = [point((*p, high)) for p in xy]
    if not all(point_is_free(model, p) for p in below + above):
        return None
    low_section = _section(model, atlas, low)
    high_section = _section(model, atlas, high)
    before = _on_slice(model, atlas, low_section, seeds + xy, low)
    after = _on_slice(model, atlas, high_section, seeds + xy, high)
    below_clear = segment_is_free(model, *below)
    above_clear = segment_is_free(model, *above)
    if (
        set(before[:2]) != set(before[2:])
        or len(set(after)) != 1
        or below_clear
        or not above_clear
    ):
        return None
    return dict(
        below_clear=below_clear,
        above_clear=above_clear,
        below_nm=[list(map(str, p)) for p in below],
        above_nm=[list(map(str, p)) for p in above],
        below_pieces=before,
        above_pieces=after,
    )


def _enclosure(xyz):
    return [[str(v.lower), str(v.upper)] for v in xyz]


@attributed('geometry', route='benchlab', retain=False)
def find_pass(model: Model, search_nm: tuple[F, F], max_width_nm: F) -> dict:
    """Find a single locally supported pass with location inferred from the slices."""
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    seeds, low, high, areas = _bracket(model, atlas, search_nm, max_width_nm)
    result = dict(
        height_bracket_nm=[str(low), str(high)],
        seed_xy_nm=[list(map(str, p)) for p in seeds],
        lower_slice_areas_nm2=areas,
    )
    supported = []
    for atoms, xyz in _candidates(model, low, high):
        bridge = _bridge(model, atlas, seeds, atoms, xyz, low, high)
        if bridge:
            supported.append(
                (
                    dict(atoms=[a.source_id for a in atoms], xyz_nm=_enclosure(xyz)),
                    bridge,
                )
            )
    if len(supported) != 1:
        return dict(
            result, status='unresolved', supported_candidates=[c for c, _ in supported]
        )
    ((candidate, bridge),) = supported
    return dict(result, status='resolved', candidate=candidate, bridge=bridge)


def circle_reference(model: Model, src: dict) -> dict:
    """Use the independent three-circle equation on the middle section."""
    domain = model.domain
    assert isinstance(domain, Box)
    h = src['rise_nm']
    middle = [a for a in model.atoms if a.center[0] == 0]
    (center,) = [a for a in middle if a.center[1] == 0]
    radius = center.radius + model.probe
    result = {}
    for name, sign, w in (
        ('north', 1, domain.upper[1]),
        ('south', -1, -domain.lower[1]),
    ):
        (side,) = [a for a in middle if a.center[1] == sign * w]
        if side.center[2] != 0 or side.radius != center.radius:
            raise ValueError(
                'The middle-circle formula requires the registered equal radii'
            )
        # u = slope*z + intercept from subtracting the two circle equations.
        slope, intercept = h / w, (w * w - h * h) / (2 * w)
        a, b, c = (
            1 + slope * slope,
            slope * intercept - h,
            intercept * intercept + h * h - radius * radius,
        )
        z = (_sqrt(b * b - a * c, 128) - _exact(b)) / _exact(a)
        u = _exact(intercept) + _exact(slope) * z
        if not h < z.lower <= z.upper < radius or not 0 < u.lower <= u.upper < w:
            raise ArithmeticError(
                'A wall pass falls outside the overlap of the middle circles'
            )
        result[name] = dict(
            atoms=sorted((center.source_id, side.source_id)),
            xyz_nm=_enclosure((_exact(0), _exact(sign) * u, z)),
        )
    return result


def _caps(model, src):
    domain = model.domain
    assert isinstance(domain, Box)
    for height in src['caps_nm']:
        yield (
            height,
            replace(
                model, domain=Box(domain.lower, point((*domain.upper[:2], height)))
            ),
        )


def reference() -> dict:
    """Check both strict transitions with a separate power-cell validator."""
    model, src = fixture()
    circles = circle_reference(model, src)
    north, south = [
        list(map(F, circles[name]['xyz_nm'][2])) for name in ('north', 'south')
    ]
    below, middle, above = src['caps_nm']
    if not below < north[0] <= north[1] < middle < south[0] <= south[1] < above:
        raise ArithmeticError('The caps must separate the two wall pass heights')
    domain = model.domain
    assert isinstance(domain, Box)
    receipts = []
    for (height, capped), expected in zip(
        [*_caps(model, src), (domain.upper[2], model)],
        [False, True, True, True],
        strict=True,
    ):
        checked = CheckedTopology(capped, topology_certificate(capped))
        anchors = {
            name: point((sign * src['unit_nm'], 0, height))
            for name, sign in (('left', -1), ('right', 1))
        }
        row = checked.query_anchors(anchors=anchors, pairs=[('left', 'right')])
        if row['pairs'][0]['connected'] != expected:
            raise ArithmeticError(
                'The independent validator disagrees with the middle-circle barrier'
            )
        receipts.append(
            dict(
                height_nm=str(height),
                connected=expected,
                inventory=[
                    checked.result[key]
                    for key in ('n_components', 'n_boundary_patches')
                ],
                certificate_sha256=row['topology_certificate_sha256'],
            )
        )
    return dict(
        model_sha256=model.digest,
        protocol_sha256=PROTOCOL,
        circles=circles,
        caps=receipts,
        patch_counts=[0, 1, 2],
    )


def read_reference() -> dict:
    """Read the frozen 3D validation and independent wall equation results."""
    return json.loads(
        gzip.decompress(base._read('raised_wall_reference_v1.json.gz', REFERENCE))
    )


def _wall_support(model, data, areas, candidate, above):
    """Bind the candidate to the limiting surfaces on the wet mesh."""
    low_point, high_point = (point(list(map(F, p))) for p in above)
    p = point([(a + b) / 2 for a, b in zip(low_point, high_point, strict=True)])
    located = locate(data, p)
    support: dict[int, list[int]] = {i: [] for i in candidate['atoms']}
    for rid in located['region_ids']:
        for i in support:
            a = areas['regions'][rid]['atoms'].get(i)
            if a and puw.get_value(a['wall']['interval'][0], to_unit='nm**2') > 0:
                support[i].append(rid)
    if not all(support.values()) or not point_is_free(model, p):
        raise ArithmeticError('The localized pass has incomplete native wall evidence')
    return dict(point_nm=list(map(str, p)), regions_by_atom=support)


def observe(ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Compare geometric localization to the independent reference and native graph."""
    model, src = fixture()
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    data = getattr(topo, 'dfnd', None)
    if not isinstance(data, DFNDData) or data.dfn.region_graph is None:
        raise ArithmeticError('The wall transfer needs a captured strict graph')
    inventory = [len(data.dfn.region_graph[key]) for key in ('components', 'openings')]
    prediction = find_pass(model, src['search_nm'], src['max_bracket_width_nm'])
    if prediction['status'] != 'resolved':
        raise ArithmeticError('The wall pass could not be localized on this transfer')
    candidate = prediction['candidate']
    north = ref['circles']['north']
    if (
        model.digest != ref['model_sha256']
        or PROTOCOL != ref['protocol_sha256']
        or inventory != ref['caps'][-1]['inventory']
        or candidate['atoms'] != north['atoms']
        or any(
            max(F(a[0]), F(b[0])) > min(F(a[1]), F(b[1]))
            for a, b in zip(candidate['xyz_nm'], north['xyz_nm'], strict=True)
        )
    ):
        raise ArithmeticError(
            'The localized pass disagrees with the independent middle-circle geometry'
        )
    sections = []
    for (height, capped), patches in zip(
        _caps(model, src), ref['patch_counts'], strict=True
    ):
        cut = Sections(capped).cut(point((0, 0, 0)), point((1, 0, 0)))
        if len(cut.parts) != patches:
            raise ArithmeticError('Unexpected number of middle-plane apertures')
        sections.append(
            dict(
                height_nm=str(height),
                patches=patches,
                area_nm2=[_enclosure((p.area,))[0] for p in cut.parts],
            )
        )
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    areas = topo.get_feature_wall_areas(parent.feature_id)
    path = [point(list(map(F, p))) for p in prediction['bridge']['above_nm']]
    return dict(
        full_inventory=inventory,
        prediction=prediction,
        sections=sections,
        wall_support=_wall_support(
            model, data, areas, candidate, prediction['bridge']['above_nm']
        ),
        traced_bridge=trace(model, data, path),
        source_attribution=data.attribution,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('reference', 'observe'))
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    cli = parser.parse_args()
    _write(
        cli.output,
        reference()
        if cli.stage == 'reference'
        else observe(read_reference(), backend=cli.backend),
    )
