"""Replay the registered two-mouth experiment with split wet carriers."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import adaptive_throat as first
from devtools.benchlab import buried_split_reference as ref
from devtools.benchlab import mouth_competition as competition
from devtools.benchlab import region_transfer as lineage
from devtools.benchlab import split_mouth_search as rule
from devtools.benchlab.chamber_lineage import parent_pairs
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.two_chamber_tube import CASE
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

REFERENCE = '0db251e3877decc49c08f133f975946d063bc26d6309d7ca64f93c71e85dfbe0'
RULE = '2fa9266e25267ef99e87ef4ee7e04c0fc7326ccb1f89ae77c1a2e28bae2a5106'


def predict(name: str) -> tuple[dict, dict]:
    """Query one mesh throughout the search, without reference observations."""
    model = ref.fixture(name)
    base = native_data(model, backend='python')
    start = float(model.probe)
    cache = {}

    def query(radius):
        data = (
            base
            if radius == start
            else base.at_probe(puw.quantity(radius, 'nm'), backend='python', workers=1)
        )
        if data.network is not base.network or data.dfn.query.probe_radius != radius:
            raise ValueError('Unexpected mesh or radius')
        cache[radius] = data
        return rule.observe(data.dfn.region_graph)

    result = rule.scan(start, query)
    for sample in result['samples']:
        data = cache[sample['probe_nm']]
        sample['result_key'] = data.dfn.parameters['result_key']
    return result, cache


def original(name: str) -> dict:
    """Read the pre-existing tube observations only after the search."""
    raw = (CASE / 'closure_refinement_results_v1.json.gz').read_bytes()
    if sha256(raw).hexdigest() != ref.spec()['parent_results_sha256']:
        raise ValueError('Original tube observations changed')
    return json.loads(gzip.decompress(raw))['cases'][name]


def _history(samples):
    # An empty hull, a sealed room and two open rooms must remain distinct.
    return [(s['probe_nm'], sorted(len(m) for _, m in s['groups'])) for s in samples]


def compare_history(result: dict, prior: dict) -> None:
    """Require identical sample radii, finite communication and selection."""
    initial, extra = prior['initial'], prior['refined']
    if (
        _history(result['samples']) != _history(initial['samples'] + extra['samples'])
        or result['first'] != {k: initial[k] for k in ('status', 'selected', 'bounds')}
        or result['second'] != dict(status=extra['status'], count=len(extra['samples']))
        or result['bounds'] != extra['bounds']
        or result['selected'] != (initial['selected'] or extra['selected'])
    ):
        raise ArithmeticError('Communication history changed with the mesh')


def verify_terminal_owners(incidence: dict) -> dict:
    """Give each surviving entrance a physical end using independent witnesses."""
    native, proof = incidence['native'], incidence['proof']
    competition.check_incidence(native, proof)
    loc = proof['locations']
    ends = {loc[k]['opening']: k for k in ('left', 'right') if loc[k]['free']}
    if set(ends) != {p for patches in proof['incidence'].values() for p in patches}:
        raise ArithmeticError('Missing terminal landmark')
    return {
        o['id']: ends[loc[f'patch_{o["patch_ids"][0]}']['opening']]
        for o in native['openings']
    }


def _check(data, model):
    model = replace(model, probe=Fraction(data.dfn.query.probe_radius))
    incidence = competition._check(data, model)
    ends = verify_terminal_owners(incidence)
    graph = data.dfn.region_graph
    faces = {
        p['id']: sorted(p['atom_indices']) for p in graph['patches'] if p['on_hull']
    }
    supports = {
        ends[o['id']]: sorted(faces[p] for p in o['patch_ids'])
        for o in graph['openings']
    }
    (cell,) = [c for c in graph['cells'] if c['atom_indices'] == [16, 17, 18, 19]]
    nodes = cell['region_ids']
    points = {str(i): lineage._witness(graph['nodes'][i]) for i in nodes}
    local, _ = _measure_with_context(
        replace(model, domain=ref.central_cell(model)), {**ref.anchors(), **points}
    )
    loc = local['locations']
    labels = {loc[str(i)]['region']: i for i in nodes}
    axial = {k: loc[k]['region'] for k in ref.anchors()}
    if (
        not all(p['free'] for p in loc.values())
        or len(labels) != len(nodes)
        or set(labels) != set(local['incidence'])
        or set(axial.values()) != set(labels)
        or local['regions'] != incidence['proof']['regions']
    ):
        raise ArithmeticError('Central partition differs from the two axial regions')
    anchors = {k: labels[v] for k, v in axial.items()}
    hull = incidence['proof']['locations']
    for k, side in [('west', 'left'), ('east', 'right')]:
        if hull[f'node_{anchors[k]}']['region'] != hull[side + '_room']['region']:
            raise ArithmeticError('Central region reaches the wrong room')
    return dict(incidence=incidence, supports=supports, local=local, anchors=anchors)


def _transfer(base, lower, upper, model, check):
    graph = base.dfn.region_graph
    names = {
        tuple(c['atom_indices']): '-'.join(map(str, c['atom_indices']))
        for c in graph['cells']
    }
    transfer = lineage.transfer_regions(base, upper, names)
    parents = {i: j for i, j in parent_pairs(base, lower, backend='python')}
    via_lower = [
        [i, parents[j]] for i, j in parent_pairs(lower, upper, backend='python')
    ]
    if transfer['pairs'] != via_lower:
        raise ArithmeticError('Local transfer depends on the intermediate probe')
    references = [lineage._references([base, upper], i, names, model) for i in (0, 1)]
    lineage.check_pairs(transfer, references[0], 1)
    ends = verify_terminal_owners(check['incidence'])
    later = upper.dfn.region_graph
    reached = {o['component_id']: ends[o['id']] for o in later['openings']}
    sides = {str(n['id']): reached[n['component_id']] for n in later['nodes']}
    if [sides[str(check['anchors'][k])] for k in ('west', 'east')] != ['left', 'right']:
        raise ArithmeticError('Expected one descendant per end')
    return dict(
        transfer=transfer,
        references=references,
        via_lower=via_lower,
        reached_ends=reached,
        child_ends=sides,
        cuts=rule.cuts(graph, transfer),
    )


@attributed('dfnd', route='benchlab')
def measure(name: str) -> dict:
    """Compare the blind selection with the parent tube and the all-atom checker."""
    prediction, cache = predict(name)
    compare_history(prediction, original(name))
    model = ref.fixture(name)
    start = float(model.probe)
    lo, hi = prediction['bounds']
    largest = max(a.radius for a in model.atoms)
    if (
        not (Fraction(lo) + largest) ** 2
        < Fraction(9, 32)
        <= (Fraction(hi) + largest) ** 2
    ):
        raise ArithmeticError('Missed the first physical event')
    base = cache[start]
    legacy, observed = first.search(base)
    last = next(reversed(observed))
    split = [
        c['atom_indices']
        for c in observed[last].dfn.region_graph['cells']
        if len(c['region_ids']) > 1
    ]
    comparison = dict(
        status=legacy['status'],
        selected=legacy['selected'],
        last_nm=last,
        split_carriers=split,
    )
    checks = {
        k: _check(cache[r], model)
        for k, r in [('start', start), ('lower', lo), ('upper', hi)]
    }
    first_faces = checks['start']['supports']
    for check in checks.values():
        for end, faces in check['supports'].items():
            if not all(f in first_faces[end] for f in faces):
                raise ArithmeticError('Triangle label disagrees with the physical end')
    result = dict(prediction=prediction, legacy=comparison, checks=checks)
    if prediction['selected'] is not None:
        result.update(_transfer(base, cache[lo], cache[hi], model, checks['upper']))
    return result


def run() -> dict:
    """Replay the four paired controls and bind the frozen evidence."""
    archive = CASE / 'buried_split_reference_v1.json.gz'
    if (
        sha256(archive.read_bytes()).hexdigest() != REFERENCE
        or sha256(Path(rule.__file__).read_bytes()).hexdigest() != RULE
    ):
        raise ValueError('Reference observations or selector changed')
    cfg = ref.spec()
    return dict(
        schema='topomt.benchlab.buried-split-results/1',
        protocol_sha256=ref.PROTOCOL,
        input_sha256=ref.INPUT,
        reference_sha256=REFERENCE,
        rule_sha256=RULE,
        parent_results_sha256=cfg['parent_results_sha256'],
        cases={k: measure(k) for k in cfg['left_radius_offset_from_throat_nm']},
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, run())
