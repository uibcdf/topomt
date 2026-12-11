"""Predict open chamber supports with displaced necks or mouths, using graph data."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from typing import Literal

from devtools.benchlab.chamber_lineage import (
    UnresolvedInclusion,
    _schedule,
    parent_pairs,
)
from devtools.benchlab.channel_junction_extent import extent
from devtools.benchlab.four_window_chamber_reference import CASE, INPUT_SHA, fixture
from devtools.benchlab.probe_access_volumes import native_data
from devtools.reference_validator.model import Atom, Box, Model, point
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._component_graph import _distances, _incidence

INPUT = '1449483bb65b9ee301bf6d6260b9096dea3473aaa7d01550fb09029e89c86a62'
PROTOCOL = '604ce55f45a7d4d7b1b939f3f313d5096b314d0a41c3969339796d4c6fe5178d'
STATES = ('baseline', 'moved_neck', 'long_arm')


def config() -> dict:
    """Read the atom changes and probe schedule fixed before the controls."""
    raw = (CASE / 'neck_controls_input_v1.json').read_bytes()
    spec = json.loads(raw)
    if (
        sha256(raw).hexdigest() != INPUT
        or spec['parent_input_sha256'] != INPUT_SHA
        or sha256((CASE / 'neck_controls_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The registered experiment has changed')
    return spec


def model(state: str, probe_nm: float) -> Model:
    """Construct the baseline or one registered treatment in physical coordinates."""
    spec = config()
    base = fixture(spec['parent_state'], probe_nm)
    if state == 'baseline':
        return base
    h = Fraction(spec['spacing_nm'])
    if state == 'moved_neck':
        edit = spec[state]
        sites = {point([v * h for v in p]) for p in edit['reduce_sites']}
        if not sites <= {a.center for a in base.atoms}:
            raise ValueError('Missing atoms in the original east neck')
        atoms = tuple(
            replace(a, radius=Fraction(edit['radius_nm'])) if a.center in sites else a
            for a in base.atoms
        )
        return replace(base, atoms=atoms, source_sha256=INPUT)
    if state != 'long_arm':
        raise ValueError(f'Unknown control {state}')
    assert isinstance(base.domain, Box)
    edit = spec[state]
    east = h * edit['extra_east_layer_lattice']
    sides = [
        range(int(lo / h), int(hi / h) + 1)
        for lo, hi in zip(base.domain.lower[1:], base.domain.upper[1:])
    ]
    yz = [p for p in product(*sides) if list(p) != edit['vacancy_yz']]
    start = max(a.source_id for a in base.atoms) + 1
    extra = tuple(
        Atom(i, point([east, h * y, h * z]), Fraction(edit['radius_nm']))
        for i, (y, z) in enumerate(yz, start)
    )
    box = Box(base.domain.lower, point((east, *base.domain.upper[1:])))
    return replace(base, atoms=base.atoms + extra, domain=box, source_sha256=INPUT)


def profiles(fields: dict, footprint: set, region: int) -> tuple[list, list]:
    """Return sorted raw distances and offsets from each mouth's nearest core."""
    return (
        sorted(d[region] for d in fields.values()),
        sorted(d[region] - min(d[v] for v in footprint) for d in fields.values()),
    )


def class_distances(profile: list, calibration: dict) -> dict:
    """Measure L1 distance to the nearest registered exemplar for each class."""
    return {
        group: min(
            sum(abs(x - y) for x, y in zip(profile, sample, strict=True))
            for sample in samples
        )
        for group, samples in calibration.items()
    }


@attributed('dfnd', route='benchlab')
def observe(state: str, *, backend: Literal['python', 'rust']) -> dict:
    """Track a junction across the three cuts and record its tied mouth profiles."""
    radii = config()['probe_radii_nm']
    return _observe_model(model(state, radii[0]), radii, backend=backend)


def _opening_candidates(
    components: list[dict], *, component_scoped: bool
) -> list[dict]:
    if not component_scoped and len(components) != 1:
        return []
    return [c for c in components if len(c['opening_ids']) == 4]


def _observe_model(
    source: Model,
    radii: list,
    *,
    backend: Literal['python', 'rust'],
    component_scoped: bool = False,
) -> dict:
    """Apply the same graph-only protocol to a fixed structure across probe cuts."""
    if source.probe != Fraction(radii[0]):
        raise ValueError('The starting model must use the first registered probe')
    base = native_data(source, backend=backend)
    cuts = [
        base,
        *(
            base.at_probe(puw.quantity(r, 'nm'), backend=backend, workers=1)
            for r in radii[1:]
        ),
    ]
    rows = []
    for r, data in zip(radii, cuts, strict=True):
        graph = data.dfn.region_graph
        assert graph is not None
        rows.append(
            dict(
                probe_nm=r,
                result_key=data.dfn.parameters['result_key'],
                model_sha256=replace(source, probe=Fraction(r)).digest,
                incidence=[len(c['opening_ids']) for c in graph['components']],
                regions=len(graph['nodes']),
            )
        )
    graph = base.dfn.region_graph
    assert graph is not None
    record = dict(cuts=rows)
    starting = _opening_candidates(
        graph['components'], component_scoped=component_scoped
    )
    if not starting:
        return dict(record, status='missing_open_component')
    if len(starting) > 1:
        return dict(
            record,
            status='ambiguous_open_component',
            candidate_component_ids=[c['id'] for c in starting],
        )
    (chosen,) = starting
    if component_scoped:
        record['open_component_id'] = chosen['id']
        record['other_open_cut_component_ids'] = [
            c['id'] for c in graph['components'] if c['id'] != chosen['id']
        ]
    adj, _, mouths = _incidence(graph, chosen)
    band = extent(adj, mouths)['initial']
    if band is None or len(band['zones']) != 1:
        return dict(record, status='missing_or_ambiguous_zone')
    links = {}
    for a, b in zip(cuts, cuts[1:]):
        pair: dict
        try:
            pair = dict(pairs=parent_pairs(a, b, backend=backend))
        except UnresolvedInclusion as error:
            pair = dict(unresolved=str(error))
        links[a.dfn.query.probe_radius, b.dfn.query.probe_radius] = pair
    selected = _schedule(
        cuts, links, adj, set.union(*mouths.values()), set(band['zones'][0])
    )
    record.update(lineage=selected, inclusions=list(links.values()))
    if selected['status'] != 'selected':
        return dict(record, status=selected['status'])
    sel = selected['selection']
    if sel['probe_nm'] != radii[1]:
        return dict(record, status='missing_first_closure')
    distances = {m: _distances(adj, vs) for m, vs in mouths.items()}
    footprint = set(sel['supports']['footprint'])
    signatures = {}
    for i in sel['ties']:
        raw, relative = profiles(distances, footprint, i)
        signatures[i] = dict(raw=raw, relative=relative)
    return dict(record, status='selected', signatures=signatures)


def _classify(row, training):
    sel = row['lineage']['selection']
    supports = dict(sel['supports'])
    votes = {}
    for method in ('raw', 'relative'):
        votes[method] = {
            i: class_distances(v[method], training[method])
            for i, v in row['signatures'].items()
        }
        selected = set(supports['nearer'])
        unresolved = []
        for i, dist in votes[method].items():
            if dist['central'] < dist['arm']:
                selected.add(i)
            elif dist['central'] == dist['arm']:
                unresolved.append(i)
        supports[method] = sorted(selected)
        supports[method + '_or_tied'] = sorted(selected.union(unresolved))
    row.update(supports=supports, votes=votes)


def predict() -> dict:
    """Fit only the baseline ties and freeze all three states for later scoring."""
    cfg = config()
    archive = (CASE / 'lineage_predictions_v1.json.gz').read_bytes()
    if sha256(archive).hexdigest() != cfg['lineage_predictions_sha256']:
        raise ValueError('Changed calibration source')
    previous = json.loads(gzip.decompress(archive))['states'][cfg['parent_state']]
    states = {}
    training = {}
    for state in STATES:
        py = observe(state, backend='python')
        rs = observe(state, backend='rust')
        credit = dict(
            python=py.pop('scientific_attribution', None),
            rust=rs.pop('scientific_attribution', None),
        )
        if py != rs:
            raise ValueError(f'Native implementations disagree on {state}')
        if state == 'baseline':
            if (
                py['cuts'][0]['result_key'] != previous['cuts'][0]['result_key']
                or py['status'] != 'selected'
            ):
                raise ValueError('Changed baseline graph')
            labels = cfg['calibration']
            if sorted(labels['central_ties'] + labels['arm_ties']) != sorted(
                py['signatures']
            ):
                raise ValueError('Calibration must account for every original tie')
            training = {
                method: {
                    group: [
                        py['signatures'][i][method] for i in labels[group + '_ties']
                    ]
                    for group in ('central', 'arm')
                }
                for method in ('raw', 'relative')
            }
        if py['status'] == 'selected':
            _classify(py, training)
        states[state] = dict(py, scientific_attribution=credit)
    return dict(
        schema='topomt.benchlab.neck-controls.predictions/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        calibration=training,
        states=states,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_bytes(
        gzip.compress(
            json.dumps(predict(), sort_keys=True, separators=(',', ':')).encode(),
            mtime=0,
        )
    )
