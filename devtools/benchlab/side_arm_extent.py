"""Compare distal depth groups with the habitable volume on each side of a gate."""

import argparse
import gzip
import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.bottom_up_study import BLIND, LAB, SOURCES
from devtools.benchlab.junction_profiles import free_volume_partition
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.side_arm_reference import REJOINED, fixture
from devtools.benchlab.wide_side_window import CASE
from devtools.benchlab.wide_side_window import fixture as wide_fixture
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.verify._interval import _exact, _outward
from topomt._ackredit import attributed
from topomt.tools.features import FeatureExtentReference

WIDE_GRAPH = CASE / 'observations_v1.json.gz'
NARROW_TREES = BLIND / 'bottom_up_v1.json.gz'
WIDE_SHA = '3532d5808f9efe09b1d9f641f1e4fe4c61292251e4b7d040facd236023dc65af'
TREE_SHA = '834f20288ae2bffe7ac4e88ac97cb5bd70b48ae7bcefa99d8d338b5becef42a4'
PROTOCOL_SHA = 'cf3e84c42680db775ab3d251c50b770bddaa3f94e8dec45b1eb7abac68a20a61'
STATES = ('blind', 'wide', 'rejoined_left_blocked', 'rejoined', 'plugged')
BUDGET = Fraction(1, 10**9)


def _read(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f'Unexpected study input {path.name}')
    return json.loads(gzip.decompress(raw) if path.suffix == '.gz' else raw)


def _span(interval):
    return [str(interval.lower), str(interval.upper)] if interval is not None else None


def reference_cut(upper: dict, lower: dict, edges: list[dict]) -> dict:
    """Locate section crossings when every region lies wholly on one side."""
    above = {i for i in upper if upper[i].lower > 0 and lower[i].upper == 0}
    below = {i for i in lower if lower[i].lower > 0 and upper[i].upper == 0}
    both = {i for i in upper if upper[i].lower > 0 and lower[i].lower > 0}
    unknown = upper.keys() - above - below - both
    crossings = None
    if not both and not unknown:
        crossings = [e for e in edges if len(above.intersection(e['region_ids'])) == 1]
    return dict(
        upper_ids=sorted(above),
        lower_ids=sorted(below),
        straddling_ids=sorted(both),
        unresolved_ids=sorted(unknown),
        crossings=crossings,
    )


def _agreement(a, b):
    if max(a.lower, b.lower) > min(a.upper, b.upper) or (
        max(a.upper, b.upper) - min(a.lower, b.lower) > BUDGET
    ):
        raise ArithmeticError('Volume intervals disagree or exceed the study precision')


def _measure(model, plane, carriers):
    domain = model.domain
    if not isinstance(domain, Box) or not domain.lower[1] < plane < domain.upper[1]:
        raise ValueError('The transverse plane must be inside the lattice box')
    low, high = domain.lower, domain.upper
    sections = dict(
        hull=None,
        upper=Box(point((low[0], plane, low[2])), high),
        lower=Box(low, point((high[0], plane, high[2]))),
    )
    totals, regions = {}, {}
    for key, section in sections.items():
        total, parts = free_volume_partition(model, carriers, section=section)
        totals[key] = _outward(total, 128)
        regions[key] = {i: _outward(v, 128) for i, v in parts.items()}
        _agreement(totals[key], sum(regions[key].values(), _exact(0)))
    _agreement(totals['hull'], totals['upper'] + totals['lower'])
    for i in carriers:
        _agreement(regions['hull'][i], regions['upper'][i] + regions['lower'][i])
        if regions['hull'][i].lower <= 0:
            raise ValueError('A strict region lacks certified positive volume')
    return totals, regions


def _inputs(state):
    if state in ('wide', 'plugged'):
        model, cfg = wide_fixture(state)
        path, digest = WIDE_GRAPH, WIDE_SHA
        ref_path = CASE / 'reference_v1.json'
    else:
        model, cfg, _ = fixture(state)
        folder = REJOINED if state.startswith('rejoined') else BLIND
        path = folder / (
            'rejoined_dfnd_v1.json.gz'
            if folder == REJOINED
            else 'blind_dfnd_v1.json.gz'
        )
        digest = SOURCES[path]
        ref_path = folder / (
            'left_blocked_reference_v1.json'
            if state.endswith('_blocked')
            else 'reference_v1.json'
        )
    profiles = _read(path, digest)[state]
    profile = profiles['python']
    reference = _read(ref_path, profile['reference_sha256'])
    if path == WIDE_GRAPH:
        reference = reference[state]
        frozen = profile['components']
        windows = reference['window_count']
    else:
        saved_tree = _read(NARROW_TREES, TREE_SHA)['cases'][state]
        if (
            saved_tree['source_sha256'] != digest
            or saved_tree['result_key'] != profile['result_key']
        ):
            raise ValueError('The saved depth tree belongs to a different graph')
        frozen = saved_tree['components']
        windows = len(reference['plane']['windows'])
    if reference['model_sha256'] != model.digest or any(
        p['model_sha256'] != model.digest
        or p['regions'] != profile['regions']
        or p['anchors'] != profile['anchors']
        or p['result_key'] != profile['result_key']
        or not all(p['agreement'].values())
        for p in profiles.values()
    ):
        raise ValueError('Source models, strict regions or registered points disagree')
    for left, right in zip(
        profile['components'], profiles['rust']['components'], strict=True
    ):
        if any(
            left[k] != right[k]
            for k in (
                'id',
                'region_ids',
                'edges',
                'mouths',
                'simple_transit_region_ids',
            )
        ):
            raise ValueError('The original Python and Rust graph partitions differ')
    return model, cfg, path, digest, profile, frozen, windows


@attributed('dfnd', route='benchlab')
def observe(state: str) -> dict:
    """Measure one fixed gate state against the audited atomic and graph records."""
    model, cfg, path, digest, profile, frozen, windows = _inputs(state)
    data = native_data(model, backend='python')
    graph = data.dfn.region_graph
    assert graph is not None
    cells = {c['tetrahedron_id']: c for c in graph['cells']}
    carriers = {
        n['id']: tuple(cells[n['tetrahedron_id']]['atom_indices'])
        for n in graph['nodes']
    }
    if (
        profile['result_key'] != data.dfn.parameters['result_key']
        or len(set(tuple(sorted(v)) for v in carriers.values())) != len(carriers)
        or carriers != {r['id']: tuple(r['atom_indices']) for r in profile['regions']}
    ):
        raise ValueError(
            'The study requires one matched strict region per wet tetrahedron'
        )
    trees = {}
    for c in frozen:
        tree = data.analyze_component(c['id']).bottom_up()
        # JSON normalizes the integer plateau contact keys in the live result.
        if json.loads(json.dumps(tree['levels'])) != c['tree']['levels']:
            raise ValueError('Public depth groups differ from the frozen tree')
        trees[c['id']] = tree
    plane = Fraction(cfg['transverse_y']) * Fraction(cfg['spacing_nm'])
    totals, parts = _measure(model, plane, carriers)
    upper, lower = parts['upper'], parts['lower']
    support_key = profile['result_key'] + '/strict-regions'
    reference_key = profile['reference_sha256'] + '/above-y-' + str(plane) + '-nm'
    reference = FeatureExtentReference(
        {i: (_span(upper[i]), _span(lower[i])) for i in carriers},
        unit='nm**3',
        support_key=support_key,
        reference_key=reference_key,
    )
    distal = profile['anchors']['distal']
    tip = set(distal['region_ids'])
    owner = distal['component_id']
    channel = next(c for c in profile['components'] if c['mouths'])
    levels = trees[owner]['levels']

    def evaluate(ids):
        result = reference.compare(ids, support_key=support_key)
        fields = (
            'captured',
            'missed',
            'excess',
            'symmetric_difference',
            'coverage',
            'purity',
        )
        return {
            k: list(map(str, result[k])) if result[k] is not None else None
            for k in fields
        }

    cuts = []
    for row in levels or []:
        for g in row['groups']:
            if tip <= set(g['region_ids']):
                cuts.append(
                    dict(
                        depth=row['depth'],
                        event=g['event'],
                        ids=g['region_ids'],
                        scores=evaluate(g['region_ids']),
                    )
                )
    excluded = sorted(
        set(channel['region_ids']) - set(channel['simple_transit_region_ids'])
    )
    enclosed = (
        [] if levels is not None else list(data.analyze_component(owner).region_ids)
    )
    contacts = reference_cut(
        upper, lower, [e for c in profile['components'] for e in c['edges']]
    )
    return dict(
        state=state,
        model_sha256=model.digest,
        result_key=profile['result_key'],
        graph_source=str(path.relative_to(LAB)),
        graph_sha256=digest,
        tree_sha256=digest if path == WIDE_GRAPH else TREE_SHA,
        reference_sha256=profile['reference_sha256'],
        windows=windows,
        probe_nm=str(model.probe),
        section_y_nm=str(plane),
        tip_ids=sorted(tip),
        totals_nm3={k: _span(v) for k, v in totals.items()},
        region_volumes_nm3={
            i: {k: _span(table[i]) for k, table in parts.items()} for i in carriers
        },
        support_key=support_key,
        reference_key=reference_key,
        unit='nm**3',
        union_error_floor_nm3=list(
            map(
                str,
                reference.compare([], support_key=support_key)['minimum_union_error'],
            )
        ),
        reference_cut=contacts,
        cuts=cuts,
        off_transit=dict(ids=excluded, scores=evaluate(excluded)),
        enclosed=dict(ids=enclosed, scores=evaluate(enclosed)) if enclosed else None,
        depth_attribution=trees[owner]['scientific_attribution'],
    )


def study(states=STATES) -> dict:
    """Reproduce the per-region integral and every eligible depth group."""
    if sha256((CASE / 'extent_protocol.md').read_bytes()).hexdigest() != PROTOCOL_SHA:
        raise ValueError('The fixed extent protocol has changed')
    return dict(
        schema='topomt.benchlab.side-arm-extent/1',
        protocol_sha256=PROTOCOL_SHA,
        budget_nm3=str(BUDGET),
        cases={s: observe(s) for s in states},
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--states', nargs='+', choices=STATES, default=STATES)
    args = parser.parse_args()
    raw = (json.dumps(study(args.states), sort_keys=True, indent=1) + '\n').encode()
    args.output.write_bytes(
        gzip.compress(raw, mtime=0) if args.output.suffix == '.gz' else raw
    )
