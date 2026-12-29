"""Link four public point profiles to the independently checked well partitions."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from typing import Literal
from unittest.mock import patch

from devtools.benchlab import well_anchor_reference as ref
from devtools.benchlab import well_collar as wells
from devtools.benchlab import well_volume_partition as balance
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.rust_clipping import _load_extension
from devtools.reference_validator.model import Model
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery, region_graph
from topomt.dfnd.api import _topography_from_dfnd_result

ACCESS = {
    'uniform': 'fa548d735c931c8c98529d43d1950e27dfcb0e57f5d8265bc0ceeece22f3310c',
    'collar': 'aa77735db157736cc389a046cd2b57610081da12d5c06243d0cd27d6b1fb60d7',
}
VOLUMES = {
    'uniform': 'e0872af38cf7e04da04aafb6b4586af4d0a80e794d1ea06c9e4151c3d7cfe1ba',
    'collar': '9432e42ac2b7adf9cf042bd25f4366a1ea439ba516f88eba9053a449d4315132',
}
REPLAYS = {
    'uniform': 'e671b1ebab0af4f5ed688bb9262adfd652b5b17aed54670281bf832f4a2c7520',
    'collar': 'e9f664efffc6ade6796b6e58b645570907e0b454e9ee795a9c5a6769ae1eefb3',
}


def receipt(case: str) -> dict:
    """Load only the measured sweep paired with the registered sources."""
    data = _read(wells.CASE / f'{case}_anchor_ownership_v1.json.gz', REPLAYS[case])
    if (
        data['case'] != case
        or data['protocol_sha256'] != ref.PROTOCOL
        or data['volumes_sha256'] != VOLUMES[case]
        or data['profiles_sha256'] != ACCESS[case]
        or data['supplement_sha256'] != ref.DIGESTS[case]
        or data['units'] != dict(length='nm', volume='nm**3', fraction='dimensionless')
    ):
        raise ValueError('Changed well ownership inputs or units')
    return data


def match_owner(
    sample: dict, key: str, parts: dict, label: str | None
) -> list[str] | None:
    """Join one point to a component and retain missing versus empty exits."""
    if sample['result_key'] != key:
        raise ArithmeticError('The point and volume belong to different captures')
    exits = sample['openings']
    if label is None:
        fields = (
            'component_id',
            'component_key',
            'feature_id',
            'feature_type',
            'reporting',
            'openings',
        )
        if (
            sample['fit'] not in ('contact', 'overlap')
            or sample['access'] != 'excluded'
            or any(sample[k] is not None for k in fields)
        ):
            raise ArithmeticError('An excluded point acquired an owner or exits')
        return None
    part = parts.get(sample['component_id'])
    if (
        part is None
        or part['reference_id'] != label
        or sample['fit'] != 'free'
        or sample['reporting'] != 'registered'
        or sample['component_key'] != part['component_key']
        or sample['feature_id'] != part['feature_id']
        or exits is None
        or sorted(exits) != sorted(part['opening_ids'])
        or sample['access'] != ('open' if exits else 'enclosed')
        or sample['feature_type'] != ('pocket' if exits else 'void')
    ):
        raise ArithmeticError(
            'The free point does not match its independently assigned owner'
        )
    mouths = [exits[i]['mouth_id'] for i in sorted(exits)]
    if mouths and mouths != ['MOU-1']:
        raise ArithmeticError('The matched well lost its registered mouth')
    return mouths


def _checks(case: str, model: Model, previous: dict) -> dict:
    # Rebuild exact topology for every cut, borrowing only certified volumes
    # after matching the model, topology digest and earlier marker positions.
    extra = _read(wells.CASE / f'{case}_anchor_reference_v1.json.gz', ref.DIGESTS[case])
    if (
        extra['protocol_sha256'] != ref.PROTOCOL
        or extra['case'] != case
        or sha256(
            (wells.CASE / 'anchor_ownership_protocol.md').read_bytes()
        ).hexdigest()
        != ref.PROTOCOL
    ):
        raise ValueError('Changed well protocol or source')
    checks = {}
    for r in ref.PROBES:
        record = extra if r in ref.SUPPLEMENT else previous
        saved = record['reference'][str(r)]
        row, proof = _measure_with_context(replace(model, probe=r), ref.ANCHORS)
        if (
            not proof.result['topology_complete']
            or any(row[k] != saved[k] for k in row if k != 'locations')
            or any(row['locations'][k] != v for k, v in saved['locations'].items())
        ):
            raise ArithmeticError('The frozen volume uses a different region partition')
        ref.check_cut(case, r, row)
        checks[r] = (saved | row, proof)
    return checks


def _profiles(
    source: Model, backend: Literal['python', 'rust'], captures: dict, tree: dict
) -> dict:
    network = wells.build_network(source)
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=float(wells.BASE),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        min_size=0,
        workers=1,
        backend=backend,
    )
    topo = _topography_from_dfnd_result(None, network, raw)
    records = topo.to_records()
    key = tree['levels'][-1]['result_key']
    first = captures[key]
    if _state(topo, raw) != first['state']:
        raise ArithmeticError(
            'A different starting network supplied the point profiles'
        )
    samples: dict[F, dict] = {r: {} for r in ref.PROBES}
    for name, xyz in ref.ANCHORS.items():
        profile = topo.get_probe_access_profile(
            puw.quantity(list(xyz), 'nm'),
            probe_radii=puw.quantity(list(ref.PROBES), 'nm'),
            backend=backend,
        )
        if (
            profile['mesh_key'] != first['mesh_key']
            or profile['result_key'] != key
            or list(map(F, profile['position_nm'])) != list(xyz)
            or profile['hull'] != 'interior'
        ):
            raise ArithmeticError('Marker position or initial support changed')
        for r, sample in zip(ref.PROBES, profile['samples'], strict=True):
            if F(puw.get_value(sample['probe_radius'], to_unit='nm')) != r or sample[
                'from_capture'
            ] != (r == wells.BASE):
                raise ArithmeticError('A different radius supplied the point sample')
            samples[r][name] = sample
    if topo.to_records() != records or _state(topo, raw) != first['state']:
        raise ArithmeticError('Reading point profiles changed the parent')
    return samples


def _points(case, model, level, cut, reference, samples):
    result = {}
    radius = F(level['probe_radius_nm'])
    for name, xyz in ref.ANCHORS.items():
        loc = level['anchors'][name]
        sample = samples[name]
        label = reference['locations'][name]['region']
        mouths = match_owner(sample, level['result_key'], cut['components'], label)
        expected = wells.anchor_reference(replace(model, probe=radius), case, xyz)
        if (
            any(sample[k] != expected[k] for k in ('fit', 'access'))
            or any(
                sample[k] != loc[k]
                for k in ('fit', 'access', 'component_id', 'region_ids')
            )
            or tuple(map(F, loc['anchor_nm'])) != xyz
        ):
            raise ArithmeticError(
                'Point access disagrees with its geometry or the radius tree'
            )
        result[name] = dict(
            fit=sample['fit'],
            access=sample['access'],
            component_id=sample['component_id'],
            component_key=sample['component_key'],
            parent_id=sample['feature_id'],
            parent_type=sample['feature_type'],
            reference_id=label,
            opening_ids=sorted(sample['openings']) if mouths is not None else None,
            mouth_ids=mouths,
            region_ids=sample['region_ids'],
            from_capture=sample['from_capture'],
        )
    return result


def _observe(
    case: str, model: Model, checks: dict, backend: Literal['python', 'rust']
) -> dict:
    captures, tree = balance._capture_balances(
        model, checks, backend, anchors=ref.ANCHORS
    )
    selections = {
        name: balance._partition(tree, captures, checks, r, anchor)
        for name, r, anchor in balance.SELECTIONS
    }
    samples = _profiles(model, backend, captures, tree)
    if len({c['mesh_key'] for c in captures.values()}) != 1:
        raise ArithmeticError('The probe sweep must retain one mesh')
    rows = []
    for level in reversed(tree['levels']):
        r, key = F(level['probe_radius_nm']), level['result_key']
        cut = captures[key]
        reference = checks[r][0]
        markers = _points(case, model, level, cut, reference, samples[r])
        rows.append(
            dict(
                probe_nm=str(r),
                result_key=key,
                model_sha256=reference['model_sha256'],
                topology_sha256=reference['topology_sha256'],
                wet_key=cut['state']['wet_key'],
                dry_key=cut['state']['dry_key'],
                dry_cells=len(cut['state']['dry_cells']),
                anchors=markers,
            )
        )
    return dict(
        mesh_key=captures[rows[0]['result_key']]['mesh_key'],
        cuts=rows,
        selections=selections,
    )


def _compare_previous(result: dict, access: dict, volumes: dict) -> None:
    rows = {c['probe_nm']: c for c in result['cuts']}
    for name, profile in access['anchors'].items():
        for old in profile['samples']:
            row = rows[old['probe_nm']]
            sample = dict(
                row['anchors'][name],
                probe_nm=row['probe_nm'],
                result_key=row['result_key'],
            )
            if any(sample[k] != v for k, v in old.items()):
                raise ArithmeticError('A previously checked marker changed')
    for name, selection in volumes['selections'].items():
        current = {c['probe_nm']: c for c in result['selections'][name]['cuts']}
        for old in selection['cuts']:
            row = rows[old['probe_nm']]
            state = volumes['captures'][old['result_key']]['state']
            if (
                current[old['probe_nm']] != old
                or any(row[k] != state[k] for k in ('wet_key', 'dry_key', 'result_key'))
                or row['dry_cells'] != len(state['dry_cells'])
            ):
                raise ArithmeticError('An earlier graph or volume partition changed')


def study(case: str, library: Path) -> dict:
    """Compare the strict public profiles with independent finite assignments."""
    model = wells.fixture(case)
    profiles = _read(wells.CASE / f'{case}_v1.json.gz', ACCESS[case])
    volumes = _read(wells.CASE / f'{case}_volume_partition_v1.json.gz', VOLUMES[case])
    checks = _checks(case, model, volumes)
    print(case, 'finite reference checked', flush=True)
    with patch.object(region_graph, '_load_installed_extension', return_value=None):
        python = _observe(case, model, checks, 'python')
    _compare_previous(python, profiles, volumes)
    print(case, 'Python checked', flush=True)
    with patch.object(
        region_graph, '_load_installed_extension', return_value=_load_extension(library)
    ):
        rust = _observe(case, model, checks, 'rust')
    if python != rust:
        raise ArithmeticError('Python and Rust disagree on well ownership')
    print(case, 'Rust checked', flush=True)
    return dict(
        schema='topomt.benchlab.well-anchor-ownership/1',
        case=case,
        units=dict(length='nm', volume='nm**3', fraction='dimensionless'),
        protocol_sha256=ref.PROTOCOL,
        profiles_sha256=ACCESS[case],
        volumes_sha256=VOLUMES[case],
        supplement_sha256=ref.DIGESTS[case],
        backends=['python', 'rust'],
        positions_nm={k: list(map(str, p)) for k, p in ref.ANCHORS.items()},
        **python,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=wells.CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study(args.case, args.rust_library))
