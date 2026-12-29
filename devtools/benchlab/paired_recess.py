"""Compare both entrances on a single capture and count the exposed course once."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from typing import Literal
from unittest.mock import patch

from devtools.benchlab import paired_recess_reference as pair
from devtools.benchlab import terminal_recess as replay
from devtools.benchlab import terminal_reference as end
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.terminal_recess import _pair
from devtools.benchlab.trench_recess import PROBES, fixture
from devtools.benchlab.well_collar import _overlap
from devtools.reference_validator.verify.context import CheckedTopology
from topomt.dfnd import region_graph

DIGESTS = {
    F(12, 128): '5ab95c10b70e1daca1e702ec8df36d8213cfb64577a4026b42f9aec8c02a0eee',
    F(14, 128): '1b96625aebf875cf41ceb11ab203b54a8a72ff2d3bebc39cb5987c913ea4b53d',
    F(16, 128): 'afff11e1841cddf4ce6e9352fb669d1e5e084359ec0f4b6767a3a98169e39e2f',
    F(17, 128): '2b68a5d9ce6bb4fb2e7b6f3f3bf9a2e892133022b0612655114c298e29b4731e',
}


def receipt(probe: F) -> dict:
    """Check the radius, replay and its full-box reference."""
    if probe not in PROBES:
        raise ValueError('Unregistered probe')
    row = _read(pair.CASE / f'paired_{128 * probe}_v1.json.gz', DIGESTS[probe])
    if (
        row['reference_sha256'] != pair.DIGESTS[probe]
        or row['schema'] != 'topomt.benchlab.paired-recess/1'
        or F(row['probe_nm']) != probe
        or row['backends'] != ['python', 'rust']
    ):
        raise ValueError('Unmatched paired replay')
    return row


def _remainder(whole, *parts):
    lo, hi = _pair(whole['volume_nm3'])
    for part in parts:
        a, b = _pair(part['volume_nm3'])
        lo, hi = lo - b, hi - a
    if lo <= 0:
        raise ArithmeticError('No positive volume left for the course')
    return [str(lo), str(hi)]


def _recover(whole, *parts):
    if not _overlap(_pair(_remainder(whole, *parts[:-1])), parts[-1]['volume_nm3']):
        raise ArithmeticError('Inconsistent volume balance')
    walls = whole['walls_nm2']
    if set(walls) != set().union(*(p['walls_nm2'] for p in parts)):
        raise ArithmeticError('Inconsistent wall support')
    for atom, interval in walls.items():
        areas = [_pair(p['walls_nm2'][atom]) for p in parts if atom in p['walls_nm2']]
        if not _overlap((sum(a for a, _ in areas), sum(b for _, b in areas)), interval):
            raise ArithmeticError(f'Inconsistent wall area for atom {atom}')


def check_zones(zones: dict, mirror: dict[int, int], opening: int) -> None:
    """Check physical reflection even if cell or feature IDs differ."""
    for name, zone in zones.items():
        if zone['opening_ids'] != ([opening] if name == 'common' else []):
            raise ArithmeticError('Only the common course can own the exterior')
    for a, b in [('left', 'right'), ('common', 'common')]:
        x, y = zones[a], zones[b]
        mapped = {str(mirror[int(i)]): area for i, area in x['walls_nm2'].items()}
        other = y['walls_nm2']
        if (
            not _overlap(_pair(x['volume_nm3']), y['volume_nm3'])
            or mapped.keys() != other.keys()
            or any(not _overlap(_pair(v), other[i]) for i, v in mapped.items())
        ):
            raise ArithmeticError('Wall or volume breaks physical reflection')


def check_balance(section: dict, whole: dict, distal: dict) -> None:
    """Compare the middle with the reference and both one-sided measurements."""
    zones = section['zones']
    common = zones['common']
    if not _overlap(_pair(_remainder(whole, distal, distal)), common['volume_nm3']):
        raise ArithmeticError('The common volume disagrees with the cap reference')
    cuts = section['cuts']
    if not _overlap(_pair(cuts['left']['area_nm2']), cuts['right']['area_nm2']):
        raise ArithmeticError('The reflected sections have different free areas')
    for side, other in [('left', 'right'), ('right', 'left')]:
        _recover(cuts[side]['parts']['course'], zones[other], common)
    _recover(whole, zones['left'], zones['right'], common)


def _slice(topo, model, backend, name, expected, full, front, row, mirror):
    points = pair.positions()
    key = row['state']['result_key']
    walls = expected['wall_atoms']
    cuts = {}
    for side, dx in zip(pair.SIDES, (-1, 1), strict=True):
        axis = {
            'middle': points['middle'],
            name: points[side + '_' + name],
            'recess': points[side + '_recess'],
        }
        cuts[side] = replay._measure_section(
            topo,
            model,
            name,
            dict(expected, wall_atoms=walls[side]),
            front,
            key,
            backend,
            end,
            (dx, 0, 0),
            axis,
        )
    zones: dict[str, dict] = {}
    section = dict(cuts=cuts, zones=zones)
    if 'distal' in expected:
        x = F(expected['x_nm'])
        for side in pair.SIDES:
            zones[side] = cuts[side]['parts']['recess']
        central = replay._slab_walls(
            topo,
            front['feature_id'],
            key,
            points['middle'],
            (1, 0, 0),
            (-x, x),
            front['opening_ids'],
            backend,
        )
        zones['common'] = dict(
            walls_nm2=central,
            opening_ids=front['opening_ids'],
            volume_nm3=_remainder(front, zones['left'], zones['right']),
        )
        check_balance(section, front, expected['distal'])
        if not _overlap(
            _pair(_remainder(full, expected['distal'], expected['distal'])),
            zones['common']['volume_nm3'],
        ):
            raise ArithmeticError('Common volume misses the independent enclosure')
    else:
        # After both free patches disappear the parents themselves own the walls.
        zones['common'] = front
        for side in pair.SIDES:
            region = full['locations'][side + '_recess']['region']
            zones[side] = row['parents'][region]
    if sorted(map(int, zones['common']['walls_nm2'])) != walls['common']:
        raise ArithmeticError('The common support changed')
    check_zones(zones, mirror, row['opening'])
    return section


def _observe(model, saved, checked, backend):
    points = pair.positions()
    mirror = pair.reflection(model)
    walls = saved['slices']['neck']['wall_atoms']
    supports = dict(
        middle=walls['common'],
        left_recess=walls['left']['recess'],
        right_recess=walls['right']['recess'],
    )
    topo, raw, before, front, row = replay._registered_capture(
        model, saved, checked, backend, points, supports
    )
    row['reference_sha256'] = pair.DIGESTS[model.probe]
    row['routes'] = replay._query_routes(
        topo,
        model,
        front['feature_id'],
        row['opening'],
        row['state']['result_key'],
        points,
        'paired',
    )
    if row['routes']['left_approach'] != row['routes']['right_approach']:
        raise ArithmeticError('The reflected routes disagree')
    row['slices'] = {
        name: _slice(
            topo, model, backend, name, expected, saved['full'], front, row, mirror
        )
        for name, expected in saved['slices'].items()
    }
    if before != topo.to_records() or row['state'] != _state(topo, raw):
        raise ArithmeticError('A measurement changed the source')
    return row


def observe(
    probe: F, backend: Literal['python', 'rust'], library: Path | None = None
) -> dict:
    """Locate both ends and check their common course on one strict capture."""
    if not __debug__ or (backend == 'rust') != (library is not None):
        raise ValueError('Use assertions and supply a library only for Rust')
    model = fixture('paired', probe)
    saved = pair.read(probe)
    checked = CheckedTopology(model, saved['proof'])
    if checked.result['certificate_sha256'] != saved['full']['topology_sha256']:
        raise ArithmeticError('Unexpected paired topology certificate')
    extension = _load_extension(library) if library is not None else None
    with patch.object(
        region_graph, '_load_installed_extension', return_value=extension
    ):
        return _observe(model, saved, checked, backend)


def study(probe: F, library: Path) -> dict:
    """Require the entire measured result to agree on both backends."""
    py = observe(probe, 'python')
    native = observe(probe, 'rust', library)
    if py != native:
        raise ArithmeticError('Strict backends disagree on the paired recesses')
    return dict(
        schema='topomt.benchlab.paired-recess/1',
        backends=['python', 'rust'],
        rust_sha256=sha256(library.read_bytes()).hexdigest(),
        **py,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe_nm', type=F, choices=PROBES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study(args.probe_nm, args.rust_library))
