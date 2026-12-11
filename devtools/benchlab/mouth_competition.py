"""Test opening loss and internal separation on four matched atomic tubes."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import adaptive_throat as rule
from devtools.benchlab import moving_throat as prior
from devtools.benchlab.adaptive_throat_study import RULE, _reference
from devtools.benchlab.branch_attachment import _partition_matches
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.graph_boundary_study import score
from devtools.benchlab.probe_access_volumes import _check_model, native_data
from devtools.reference_validator.model import Model, point
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

PROTOCOL = '76c841119d85cd705a885c091fa626f1d181fa5d78a2cab58c02b39259dfde90'
INPUT = '9da76775bd9b079408210a0e8958dce564cac7a5556b97cfc5a27ef8b00977c0'


def _spec() -> dict:
    raw = (prior.CASE / 'mouth_competition_v1.json').read_bytes()
    cfg = json.loads(raw)
    protocol = prior.CASE / 'mouth_competition_protocol.md'
    if (
        sha256(raw).hexdigest() != INPUT
        or sha256(protocol.read_bytes()).hexdigest() != PROTOCOL
        or cfg['parent_input_sha256'] != prior.INPUT
        or cfg['search_sha256'] != RULE
        or sha256(Path(rule.__file__).read_bytes()).hexdigest() != RULE
    ):
        raise ValueError('The registered model, protocol or search changed')
    return cfg


def fixture(name: str) -> Model:
    """Perturb just the left end relative to the interior ring."""
    cfg = _spec()
    parent = prior.model_for(cfg['parent'])
    radius = max(a.radius for a in parent.atoms) + Fraction(
        cfg['left_ring_offset_from_throat_nm'][name]
    )
    end = cfg['axial_landmarks_nm']['left']
    atoms = tuple(
        replace(a, radius=radius) if a.center[0] == end else a for a in parent.atoms
    )
    return replace(parent, atoms=atoms, source_sha256=INPUT)


def check_incidence(native: dict, proof: dict) -> None:
    """Match each native region and each opening to its independent owner."""
    locations = proof['locations']
    owners = native['region_owners']
    labels = [locations[k]['region'] for k in owners]
    if not all(locations[k]['free'] for k in owners) or not _partition_matches(
        list(owners.values()), labels, set(proof['incidence'])
    ):
        raise ArithmeticError('Wet-region owners differ')
    mapping = dict(zip(owners.values(), labels, strict=True))
    remaining = set(native['hull_patches'])
    matched = set()
    for opening in native['openings']:
        region = mapping[opening['component_id']]
        patches = {f'patch_{i}' for i in opening['patch_ids']}
        if not patches or not patches <= remaining:
            raise ArithmeticError('Missing or reused hull patch')
        remaining -= patches
        refs = {locations[p]['opening'] for p in patches}
        if len(refs) != 1 or any(
            not locations[p]['free'] or locations[p]['region'] != region
            for p in patches
        ):
            raise ArithmeticError('Hull patch owner differs')
        (label,) = refs
        if label in matched or label not in proof['incidence'][region]:
            raise ArithmeticError('Opening owner differs')
        matched.add(label)
    if remaining or len(matched) != proof['openings']:
        raise ArithmeticError('Incomplete correspondence of openings')


def _check_landmarks(model, proof):
    # A transverse ring plane is closed iff its center is covered.
    # The two room centers stay free even after both closures.
    loc = proof['locations']
    expected = {}
    for name, x in _spec()['axial_landmarks_nm'].items():
        expected[name] = all(
            (Fraction(x) - a.center[0]) ** 2 + a.center[1] ** 2 + a.center[2] ** 2
            > (model.probe + a.radius) ** 2
            for a in model.atoms
        )
        if loc[name]['free'] != expected[name]:
            raise ArithmeticError('Axial clearance differs')
    if (
        not all(expected[k] for k in ('left_room', 'right_room', 'right'))
        or proof['regions'] != 2 - expected['throat']
        or proof['openings'] != 1 + expected['left']
        or (loc['left_room']['region'] == loc['right_room']['region'])
        != expected['throat']
    ):
        raise ArithmeticError('Inconsistent room or terminal geometry')
    for end in ('left', 'right'):
        if (
            expected[end]
            and loc[end]['opening']
            not in proof['incidence'][loc[end + '_room']['region']]
        ):
            raise ArithmeticError('Terminal opening belongs to the wrong room')


def _check(data, model):
    _check_model(data, model)
    graph = data.dfn.region_graph
    anchors = {
        name: point((x, 0, 0)) for name, x in _spec()['axial_landmarks_nm'].items()
    }
    owners = {}
    patches = []
    for node in graph['nodes']:
        key = f'node_{node["id"]}'
        owners[key] = node['component_id']
        anchors[key] = point(list(map(Fraction, node['witness_nm'])))
    for patch in graph['patches']:
        if patch['on_hull']:
            key = f'patch_{patch["id"]}'
            patches.append(key)
            anchors[key] = point(list(map(Fraction, patch['witness_nm'])))
    native = dict(
        region_owners=owners, hull_patches=patches, openings=graph['openings']
    )
    proof, _ = _measure_with_context(model, anchors)
    check_incidence(native, proof)
    _check_landmarks(model, proof)
    return dict(
        probe_nm=float(model.probe),
        result_key=data.dfn.parameters['result_key'],
        native=native,
        proof=proof,
    )


@attributed('dfnd', route='benchlab')
def measure(name: str) -> dict:
    """Run the blind search before revealing geometry or extra radii."""
    model = fixture(name)
    base = native_data(model, backend='python')
    search, cache = rule.search(base)
    lo, hi = search['bounds']
    largest = max(a.radius for a in model.atoms)
    if (
        not (Fraction(lo) + largest) ** 2
        < Fraction(9, 32)
        <= (Fraction(hi) + largest) ** 2
    ):
        raise ArithmeticError('Missed the first physical event')
    probes = dict(lower=lo, upper=hi, after_both=_spec()['after_both_nm'])
    if name == 'narrow_interval':
        probes['inside'] = _spec()['narrow_interval_check_nm']
    checks = {}
    for key, r in probes.items():
        data = (
            cache[r]
            if key in ('lower', 'upper')
            else base.at_probe(puw.quantity(r, 'nm'), backend='python', workers=1)
        )
        if data.network is not base.network:
            raise ValueError('The original mesh changed')
        checks[key] = _check(data, replace(model, probe=Fraction(r)))
    result = dict(search=search, checks=checks)
    if search['selected'] is not None:
        expected = _reference(model, search)
        if len(expected) != len(search['carriers']):
            raise ArithmeticError('A carrier straddles the construction plane')
        result['scores'] = score(search['sides'], expected)
    return result


def run() -> dict:
    """Retain accepted and unresolved cases with their checked evidence."""
    return dict(
        schema='topomt.benchlab.mouth-competition/1',
        protocol_sha256=PROTOCOL,
        input_sha256=INPUT,
        rule_sha256=RULE,
        cases={
            name: measure(name) for name in _spec()['left_ring_offset_from_throat_nm']
        },
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, run())
