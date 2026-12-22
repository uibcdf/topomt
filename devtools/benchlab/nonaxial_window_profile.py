"""Compare sustained width and local restrictions at sampled chamber windows."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import nonaxial_chamber_admission as admission
from devtools.benchlab import window_sides
from devtools.benchlab.chamber_boundary_area import area_bounds
from devtools.benchlab.chamber_boundary_sections import _radius_bracket, _rectangle
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.window_shape import PROBE
from devtools.reference_validator.model import point

PROTOCOL = 'a3badcaa303f118fc260e0f5167e04ca883631ea923ceffd1029916e1a1b8567'
LENGTHS = (PROBE / 2, PROBE)


def _narrowing(before, after):
    if all(upper < before[0] for _, upper in after):
        return 'supported'
    if any(lower >= before[1] for lower, _ in after):
        return 'excluded'
    return 'unresolved'


def _minimum(rows, field):
    known = [(r['position_nm'], r[field]) for r in rows if r[field] is not None]
    if len(known) != len(rows):
        return []
    best_upper = min(F(bounds[1]) for _, bounds in known)
    return [p for p, bounds in known if F(bounds[0]) <= best_upper]


def profile(case: str, cache: dict) -> dict:
    """Compare the prescribed lengths and local minima before scoring a window."""
    model, paths, necks, _ = admission._inputs(case)
    start, end = (p[0] for p in paths['turned'][:2])
    rows = []
    for fraction in admission.FRACTIONS:
        x = start + fraction * (end - start)
        section = _rectangle(0, x, F(1, 8), F(1, 8))
        area = area_bounds(model, section)
        closure = _radius_bracket(model, section)
        scales = []
        for length in LENGTHS:
            if x - length < start or x + 2 * length > end:
                raise ValueError('Profile spans must lie on the declared first leg')
            spans = [
                window_sides.side(model, 0, direction, length, point((a, 0, 0)), cache)
                for a, direction in ((x, -1), (x, 1), (x + length, 1))
            ]
            means = [tuple(F(v) / length for v in span['volume_nm3']) for span in spans]
            scales.append(
                dict(
                    length_nm=str(length),
                    next_means_nm2=[list(map(str, values)) for values in means[1:]],
                    preceding_mean_nm2=list(map(str, means[0])),
                    volume_certificates=[
                        span['volume_certificate_sha256'] for span in spans
                    ],
                    status=_narrowing(means[0], means[1:]),
                )
            )
        statuses = {s['status'] for s in scales}
        rows.append(
            dict(
                position_nm=str(x),
                sustained='excluded'
                if 'excluded' in statuses
                else ('supported' if statuses == {'supported'} else 'unresolved'),
                scales=scales,
                area_nm2=list(map(str, area)),
                closure_nm=list(map(str, closure)) if closure is not None else None,
            )
        )
    possible = [r for r in rows if r['sustained'] != 'excluded']
    selected = (
        possible[0]['position_nm']
        if len(possible) == 1 and possible[0]['sustained'] == 'supported'
        else None
    )
    return dict(
        source_sha256=model.digest,
        stations=rows,
        supported_or_unresolved=[r['position_nm'] for r in possible],
        selected_nm=selected,
        minimum_area_nm=_minimum(rows, 'area_nm2'),
        earliest_closure_nm=_minimum(rows, 'closure_nm'),
        reference_window_nm=str(necks['east'][0]),
    )


def survey() -> dict:
    """Replay the registered three case comparison with shared local certificates."""
    if (
        sha256(
            (admission.elbow.CASE / 'nonaxial_profile_protocol.md').read_bytes()
        ).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Changed nonaxial window profile protocol')
    cache: dict = {}
    return dict(
        schema='topomt.benchlab.nonaxial-window-profile/1',
        protocol_sha256=PROTOCOL,
        cases={case: profile(case, cache) for case in admission.CASES},
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, survey())
