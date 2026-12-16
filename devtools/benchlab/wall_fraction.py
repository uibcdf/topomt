"""Compare the boundary of probe-center space on two grids and across radii."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import opening_shape
from devtools.benchlab import square_window_reference as prism
from devtools.benchlab.exposed_walls import integrate
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.opening_bands import opening_areas
from devtools.benchlab.opening_shape import _save
from devtools.benchlab.probe_access_volumes import _sum, native_data
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.shape_bounds import clearance
from devtools.benchlab.wall_sections import _interval, _profiles, _reconcile
from devtools.reference_validator.verify._interval import _exact, _Interval
from topomt._ackredit import attributed

PROTOCOL = '77ba7b25ecf13c252ad3ca6e7416cced941e5f3a8f128ebf1f976e20e088c3d6'
PAIR = ('extension_4', 'central_gap')


def fraction(wall: _Interval, hull: _Interval) -> _Interval | None:
    """Bound the ratio by monotonicity in each area, preserving an empty support."""
    if min(wall.lower, hull.lower) < 0:
        raise ValueError('Areas cannot be negative')
    if not (wall.upper or hull.upper):
        return None
    if not (wall.lower or hull.lower):
        raise ArithmeticError('Boundary area may be zero')
    return _Interval(
        wall.lower / (wall.lower + hull.upper),
        wall.upper / (wall.upper + hull.lower),
    )


def pooled(rows: list[dict]) -> dict:
    """Pool disjoint patches of the original boundary before normalizing."""
    wall = _sum(r['wall'] for r in rows)
    hull = _sum(r['hull'] for r in rows)
    share = fraction(wall, hull)
    return dict(
        wall_nm2=_save(wall),
        hull_nm2=_save(hull),
        fraction=_save(share) if share is not None else None,
    )


def controls() -> list[dict]:
    """Read each parent at its own probe and preserve the source of its areas."""
    paths = [opening_shape.archive(*cut) for cut in opening_shape.CUTS]
    paths.extend(
        prism.CASE.parent
        / 'pathological_jittered_cube'
        / f'lattice_{name}_{r}_v1.json.gz'
        for name in ('perfect', 'jittered')
        for r in ('04', '14')
    )
    result = []
    for path in paths:
        raw = path.read_bytes()
        saved = json.loads(gzip.decompress(raw))
        source = saved['source']
        if 'parents' in saved:
            parents = saved['parents']
        else:
            parents = {source['parent']: saved}
        for key, row in parents.items():
            patches = row['mouths'] if 'mouths' in row else row['openings']
            wall, hull = _interval(row['wall']), _interval(row['hull'])
            if not agree(
                wall, _sum(_interval(v) for v in row['atoms'].values())
            ) or not agree(hull, _sum(_interval(v['total']) for v in patches.values())):
                raise ArithmeticError('Incomplete physical boundary')
            area = pooled([dict(wall=wall, hull=hull)])
            if 'open_share' in row and not agree(
                _exact(1) - _interval(area['fraction']), _interval(row['open_share'])
            ):
                raise ArithmeticError('Inconsistent open share')
            result.append(
                dict(
                    case=source['case'],
                    probe_A=source['probe_A'],
                    parent=key,
                    openings=len(patches),
                    archive=path.name,
                    sha256=sha256(raw).hexdigest(),
                    **area,
                )
            )
    return result


@attributed('dfnd', route='benchlab')
def measure(variant: str, probe_pm: int) -> dict:
    """Check one prism and record uncut and half-open band measurements in nm."""
    if probe_pm != 40 and (probe_pm not in (20, 55) or variant not in PAIR):
        raise ValueError('Unregistered probe or prism')
    source = replace(prism.model(variant), probe=F(probe_pm / 1000))
    prediction = prism.profile(source)
    data = native_data(source, backend='python')
    areas = opening_areas(source, data.dfn.region_graph, 'z')
    if len(areas) != prediction['predicted_openings']:
        raise ValueError('Unexpected number of physical openings')
    whole = integrate(source)[0]
    if not agree(whole['hull'], _sum(r['total'] for r in areas.values())):
        raise ArithmeticError('Uncut free hull differs from opening patches')
    volume = whole['raw'][0]
    center = [_save(m / volume) for m in whole['raw'][1:4]]
    if clearance(source, center) != 'free':
        raise ValueError('Cannot use the volume centroid as an interior station')
    bands = {}
    middle = {}
    for shift, rows in _profiles(source, data, 2).items():
        key = 'z shifted' if shift else 'z'
        apertures: dict[int, _Interval] = {}
        for opening in areas.values():
            for i, value in opening['bands'][key].items():
                apertures[i] = apertures.get(i, _exact(0)) + value
        _reconcile(rows, volume, whole['walls'], apertures)
        bands['shifted' if shift else 'original'] = [
            dict(index=i, volume_nm3=_save(r['volume']), **pooled([r]))
            for i, r in rows.items()
        ]
        if shift:
            middle['middle_3A'] = pooled([rows[2]])
        else:
            middle['middle_6A'] = pooled([rows[2], rows[3]])
    return dict(
        variant=variant,
        probe_A=probe_pm / 100,
        model_sha256=source.digest,
        openings=len(areas),
        midpoint_lateral_exit=prediction['midpoint_lateral_exit'],
        whole=dict(volume_nm3=_save(volume), center_nm=center, **pooled([whole])),
        bands=bands,
        **middle,
    )


def survey() -> dict:
    """Run the original series and the two additional matched pairs sequentially."""
    if (
        sha256((prism.CASE / 'wall_fraction_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Changed wall fraction protocol')
    profiles = [measure(name, 40) for name in prism.VARIANTS]
    profiles.extend(measure(name, radius) for radius in (20, 55) for name in PAIR)
    return dict(
        schema='topomt.benchlab.wall-fraction/1',
        protocol_sha256=PROTOCOL,
        input_sha256=prism.INPUT,
        backend='python',
        profiles=profiles,
        controls=controls(),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new destination')
    _write(args.output, survey())
