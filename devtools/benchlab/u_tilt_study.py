"""Compare station-specific outlets with full-width barriers and sliced 3D cells."""

import argparse
from fractions import Fraction as F
from importlib.metadata import version
from pathlib import Path

from devtools.benchlab import u_section_reference as base
from devtools.benchlab import u_section_study as native
from devtools.benchlab import u_tilt_reference as ref
from devtools.benchlab.aperture_study import intersections
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.bend_section_reference import CellSections
from devtools.benchlab.bend_section_study import match
from devtools.benchlab.geometric_votes import _write
from devtools.reference_validator.model import point, record_digest
from devtools.reference_validator.power_cells import topology_certificate


def planes(rows: dict) -> dict:
    """Supply the direct estimator only with station positions and plane normals."""
    return {
        key: dict(
            stations={'route': point(list(map(F, r['position_nm'])))},
            normal=tuple(r['normal']),
        )
        for key, r in rows.items()
    }


def plane_key(plane: dict) -> tuple[F, F]:
    """Identify a plane by slope and intercept, irrespective of its origin."""
    nx, _, nz = plane['normal']
    x, _, z = plane['stations']['route']
    m = F(-nx, nz)
    return m, z - m * x


def check_access(target: dict, cut: dict, labels: dict) -> None:
    """Check presence and reachability against the independent witnesses."""
    if cut['present'] != sorted(labels[k] for k in target['present']):
        raise ValueError('Unexpected opening on plane')
    if cut['reachable']['route'] != sorted(labels[k] for k in target['reachable']):
        raise ValueError('Unexpected reachable opening')


def _check_owners(parent, observed, solver, rows):
    frozen = parent['observed']
    if {k: v for k, v in observed.items() if k != 'cuts'} != {
        k: v for k, v in frozen.items() if k != 'cuts'
    }:
        raise ValueError('Changed parent, mouths or physical correspondence')
    labels = parent['labels']
    patches = {v: k for k, v in observed['checked_ids'].items()}
    if set(labels) != {'left', 'right', 'side'} or len(set(labels.values())) != 3:
        raise ValueError('Expected three different openings')
    # Confirm the predicted free ends on the hull against the 3D checker.
    points = [
        (e['endpoint_nm'], e['opening'])
        for row in rows.values()
        for e in row['ends']
        if e['opening']
    ]
    for start in range(0, len(points), 32):
        batch = points[start : start + 32]
        query = solver.checker.query_anchors(
            anchors={str(i): point(list(map(F, p))) for i, (p, _) in enumerate(batch)},
            pairs=[],
        )
        if (
            query['topology_certificate_sha256']
            != parent['physical']['topology_sha256']
        ):
            raise ValueError('Physical partition changed')
        for i, (_, key) in enumerate(batch):
            loc = query['locations'][str(i)]
            if loc['boundary_patch_id'] != patches[labels[key]]:
                raise ValueError('Wrong physical endpoint')
    return patches


def _verify_planes(parent, path, solver, rows, targets, observed):
    patches = _check_owners(parent, observed, solver, rows)
    (region,) = parent['physical']['incidence']
    checked = {}
    results = {}
    for key, plane in targets.items():
        raw = observed['cuts'][key]
        check_access(rows[key], raw, parent['labels'])
        station = plane['stations']['route']
        identity = plane_key(plane)
        if identity not in checked:
            checked[identity] = solver.cut(station, plane['normal'])
        cut = checked[identity]
        pieces = match(raw, station, cut, [region] * len(raw['pieces']), patches)
        hits = intersections(cut, path)
        # This path has two straight vertical arms. Its terminal segments
        # have indices 0 and 4. At a bevel vertex use the same integer
        # parameter regardless of which adjacent segment contains it.
        fraction = (base.TOP - station[2]) / (base.TOP - path[1][2])
        parameter = fraction if station[0] < 0 else 5 - fraction
        selected = raw['stations']['route']
        if not any(
            F(h['parameter']) == parameter
            and h['patch'] == pieces[selected]['reference_piece']
            for h in hits
        ):
            raise ValueError('Missing route station')
        results[key] = dict(
            plane=[str(x) for x in identity],
            selected=selected,
            parts=pieces,
            hits=hits,
            boundary=raw['boundary'],
            present=raw['present'],
            reachable=raw['reachable']['route'],
        )
    return results, len(checked)


def survey() -> dict:
    """Repeat the frozen U trials with both native backends and two reference checks."""
    parent = _read(
        base.ROOT / 'devguide/evidence/dfnd_u_sections_v1.json.gz', ref.PARENT
    )['cases']['window']
    model = base.model('window')
    path = base.path(model)
    physical = parent['physical']
    if physical['model_sha256'] != model.digest or parent['path_nm'] != [
        list(map(str, p)) for p in path
    ]:
        raise ValueError('Different U or path')
    rows = ref.trials(model, path)
    if record_digest(rows) != ref.PREDICTIONS:
        raise ValueError('Different geometric predictions')
    targets = planes(rows)
    observed, python = native.observe(model, targets, 'python', physical=physical)
    print('Checked Python graph and witnesses', flush=True)
    other, rust = native.observe(model, targets, 'rust', physical=physical)
    if observed != other:
        raise ValueError('Different backend results')
    print('Checked Rust graph and witnesses', flush=True)
    solver = CellSections(model, topology_certificate(model))
    results, count = _verify_planes(parent, path, solver, rows, targets, observed)
    return dict(
        schema='topomt.benchlab.u-tilt/1',
        protocol_sha256=ref.PROTOCOL,
        parent_sha256=ref.PARENT,
        predictions_sha256=ref.PREDICTIONS,
        model_sha256=model.digest,
        topology_sha256=physical['topology_sha256'],
        scipy=version('scipy'),
        labels=parent['labels'],
        path_nm=parent['path_nm'],
        band=ref.band(model),
        owner={k: v for k, v in observed.items() if k != 'cuts'},
        plane_count=count,
        predictions=rows,
        cuts=results,
        scientific_attribution=dict(python=python, rust=rust),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a fresh destination for the receipt')
    _write(args.output, survey())
