"""Compare graph-selected junctions and connected central volumes on a matched pair."""

import argparse
import gzip
import json
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.channel_junction_extent import extent
from devtools.benchlab.four_window_chamber_reference import (
    CASE,
    INPUT_SHA,
    PROTOCOL_SHA,
    REFERENCE_SHA,
    STATES,
    fixture,
    registration,
    spec,
)
from devtools.benchlab.junction_graph import _incidence
from devtools.benchlab.junction_profiles import free_volume_partition
from devtools.benchlab.probe_access_volumes import (
    _check_model,
    measure_cut,
    native_data,
    native_result,
)
from devtools.benchlab.probe_radius_tree import _opening_id
from devtools.benchlab.unequal_necks import _bounds
from devtools.reference_validator.model import point, record_digest
from devtools.reference_validator.verify._interval import _exact
from devtools.reference_validator.verify.geometry import contains, point_is_free
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.tools.features import FeatureExtentReference

EXTINCTION_SHA = 'b3a593e7ef68346bf27d9919a9233c5f3a2fc0f9f8dd4f942ec8e854b879a96c'


def _band(graph, component):
    adj, _, mouths = _incidence(graph, component)
    result = extent(adj, mouths)
    cuts = {'initial': result['initial'], **result['thinned']}
    return dict(
        component=component['id'],
        width=result['first_width'],
        cores=result['cores'],
        tested=[
            dict(hops=c['extra_hops'], valid=c['valid'], degrees=c['degrees'])
            for c in result['widths']
        ],
        selections={
            name: dict(
                zones=cut['zones'],
                degrees=cut['degrees'],
                terminal_arms=cut['terminal_arms'],
            )
            for name, cut in cuts.items()
            if cut is not None
        },
    )


def _carrier_graph(graph):
    """Compare unweighted adjacency and mouth incidence by source-atom identity."""
    cells = {c['tetrahedron_id']: sorted(c['atom_indices']) for c in graph['cells']}
    carriers = {n['id']: tuple(cells[n['tetrahedron_id']]) for n in graph['nodes']}
    if len(set(carriers.values())) != len(carriers):
        return dict(status='multiple_regions_on_one_tetrahedron')
    edges, openings = [], []
    for c in graph['components']:
        adj, _, mouths = _incidence(graph, c)
        edges.extend(
            sorted((carriers[i], carriers[j])) for i in adj for j in adj[i] if i < j
        )
        openings.extend(sorted(carriers[i] for i in ids) for ids in mouths.values())
    record = dict(
        nodes=sorted(carriers.values()), edges=sorted(edges), mouths=sorted(openings)
    )
    return dict(status='measured', sha256=record_digest(record), **record)


def _chamber_carrier_partition(model, graph, box, central):
    """Integrate whole wet carriers and their intersections with the central box."""
    members = defaultdict(set)
    cells = {c['tetrahedron_id']: tuple(c['atom_indices']) for c in graph['cells']}
    for n in graph['nodes']:
        members[n['tetrahedron_id']].add(n['id'])
    carriers = {t: cells[t] for t in members}
    _, full = free_volume_partition(model, carriers)
    total, inside = free_volume_partition(model, carriers, section=box)
    if not _agree(_bounds(total.lower, total.upper), central['volume_nm3']):
        raise ValueError(
            'The support integral disagrees with the independent central volume'
        )
    partition = {}
    centers = {atom.source_id: atom.center for atom in model.atoms}
    for t, whole in full.items():
        if all(contains(box, centers[i]) for i in carriers[t]):
            # Convexity proves exact containment despite independent interval rounding.
            if max(whole.lower, inside[t].lower) > min(whole.upper, inside[t].upper):
                raise ArithmeticError(
                    'Whole and clipped integrals disagree on a contained carrier'
                )
            outside = _exact(0)
        else:
            outside = (whole - inside[t]).clip(Fraction(), whole.upper)
        partition[t] = (
            (inside[t].lower, inside[t].upper),
            (outside.lower, outside.upper),
        )
    return members, carriers, partition


def _score_bands(model, graph, bands, box, support_key, central):
    members, _, partition = _chamber_carrier_partition(model, graph, box, central)
    ref = FeatureExtentReference(
        partition,
        unit='nm**3',
        support_key=support_key,
        reference_key=central['volume_certificate_sha256'],
    )
    for band in bands:
        for selection in band['selections'].values():
            scores = []
            for zone in selection['zones']:
                ids = set(zone)
                partial = sorted(
                    t
                    for t, group in members.items()
                    if ids & group and not group <= ids
                )
                if partial:
                    scores.append(
                        dict(status='unresolved_split_carriers', tetrahedra=partial)
                    )
                    continue
                selected = [t for t, group in members.items() if group <= ids]
                values = ref.compare(selected, support_key=support_key)
                scores.append(
                    dict(
                        status='measured',
                        **{
                            k: _bounds(*values[k]) if values[k] is not None else None
                            for k in (
                                'captured',
                                'missed',
                                'excess',
                                'coverage',
                                'purity',
                            )
                        },
                    )
                )
            selection['scores'] = scores


def _agree(a, b):
    x, y = map(Fraction, a)
    u, v = map(Fraction, b)
    return max(x, u) <= min(y, v) and max(y, v) - min(x, u) <= Fraction(
        spec()['absolute_volume_width_nm3']
    )


def _named_groups(locations, field):
    groups = defaultdict(list)
    for n, v in locations.items():
        if v[field] is not None:
            groups[v[field]].append(n)
    return sorted(sorted(names) for names in groups.values())


@attributed('dfnd', route='benchlab')
def observe(state: str, probe_nm: float, *, backend: Literal['python', 'rust']) -> dict:
    """Infer junction bands on a strict DFN and then reveal the spatial reference."""
    model = fixture(state, probe_nm)
    network, result = native_result(model, backend=backend)
    topo = _topography_from_dfnd_result(None, network, result)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    graph = data.dfn.region_graph
    bands = [_band(graph, c) for c in graph['components'] if len(c['opening_ids']) >= 3]
    carrier_graph = _carrier_graph(graph) if bands else None
    families = dict(_check_public(topo, graph))

    raw = (CASE / 'reference_v1.json').read_bytes()
    if sha256(raw).hexdigest() != REFERENCE_SHA:
        raise ValueError('The independent reference differs from the frozen artifact')
    rows = json.loads(raw)['profiles'][state]
    row = next(r for r in rows if r['probe_nm'] == probe_nm)
    hull, central = row['hull'], row['central']
    if model.digest != hull['model_sha256']:
        raise ValueError('The graph and reference models differ')
    box, tips, necks = registration()
    locations = {}
    for n, pos in (
        tips | {f'neck_{n}': v for n, v in necks.items() if n != 'center'}
    ).items():
        loc = locate_anchor(data, puw.quantity(list(pos), 'nm'), backend=backend)
        locations[n] = dict(
            free=loc['fit'] == 'free',
            region=loc['component_id'],
            opening=_opening_id(loc),
        )

    cut = measure_cut(data, model, section=box, backend=backend)
    volumes = {str(i): _bounds(v.lower, v.upper) for i, v in cut.by_region.items()}
    native = sorted(
        (v for v in volumes.values() if Fraction(v[1]) > 0),
        key=lambda v: tuple(map(Fraction, v)),
    )
    measured = sorted(
        (r['volume_nm3'] for r in central['components']),
        key=lambda v: tuple(map(Fraction, v)),
    )
    center = central['locations']['center']['region']
    anchor_ref = next(
        (r['volume_nm3'] for r in central['components'] if r['id'] == center), None
    )
    anchor_volume = volumes.get(str(locations['center']['region']))
    ends = {n: locations[n] for n in tips}
    internal = {n: locations['center' if n == 'center' else f'neck_{n}'] for n in necks}
    agreement = dict(
        hull_counts=(len(graph['components']), len(graph['openings']))
        == (hull['regions'], hull['openings']),
        mouth_incidence=sorted(len(c['opening_ids']) for c in graph['components'])
        == sorted(map(len, hull['incidence'].values())),
        fit=all(ends[n]['free'] == v['free'] for n, v in hull['locations'].items())
        and all(
            internal[n]['free'] == v['free'] for n, v in central['locations'].items()
        ),
        named_mouths=_named_groups(ends, 'opening')
        == _named_groups(hull['locations'], 'opening'),
        named_components=_named_groups(ends, 'region')
        == _named_groups(hull['locations'], 'region')
        and _named_groups(internal, 'region')
        == _named_groups(central['locations'], 'region'),
        central_total=_agree(
            _bounds(cut.fit.lower, cut.fit.upper), central['volume_nm3']
        ),
        central_components=len(native) == len(measured)
        and all(_agree(a, b) for a, b in zip(native, measured)),
        center_volume=anchor_volume is None
        if anchor_ref is None
        else anchor_volume is not None and _agree(anchor_volume, anchor_ref),
    )
    if bands:
        _score_bands(model, graph, bands, box, cut.result_key + '/tetrahedra', central)
    return dict(
        probe_nm=probe_nm,
        result_key=cut.result_key,
        model_sha256=model.digest,
        wet_regions=len(graph['nodes']),
        public=families,
        locations=locations,
        bands=bands,
        open_carrier_graph=carrier_graph,
        central_volumes_nm3=volumes,
        agreement=agreement,
    )


@attributed('dfnd', route='benchlab')
def check_endpoint(
    state: str, radius_nm: Fraction, *, backend: Literal['python', 'rust']
) -> dict:
    """Locate each closed component using strictly free witnesses on the sealed hull."""
    model = fixture(state, radius_nm)
    data = native_data(model, backend=backend)
    graph = data.dfn.region_graph
    assert graph is not None
    box, _, _ = registration()
    points = {
        n['id']: point([Fraction(x) for x in n['witness_nm']]) for n in graph['nodes']
    }
    interior, straddling = [], []
    for c in graph['components']:
        sides = {contains(box, points[i]) for i in c['region_ids']}
        if len(sides) > 1:
            straddling.append(c['id'])
        elif sides == {True}:
            interior.append(c['id'])
    return dict(
        result_key=data.dfn.parameters['result_key'],
        central_count=len(interior),
        central_ids=interior,
        straddling=straddling,
        openings=len(graph['openings']),
        witnesses_free=all(point_is_free(model, p) for p in points.values()),
    )


def study() -> dict:
    """Repeat the registered sweep on each native backend."""
    profiles = {}
    for state in STATES:
        profiles[state] = [
            {
                'python': observe(state, r, backend='python'),
                'rust': observe(state, r, backend='rust'),
            }
            for r in spec()['probe_radii_nm']
        ]
    raw = (CASE / 'extinction_v1.json').read_bytes()
    refinement = json.loads(raw)
    if (
        sha256(raw).hexdigest() != EXTINCTION_SHA
        or refinement['reference_sha256'] != REFERENCE_SHA
    ):
        raise ValueError('The extinction interval belongs to another reference')
    checks = {}
    for state, row in refinement['profiles'].items():
        counts = {cut['probe_nm']: cut['regions'] for cut in row['cuts']}
        checks[state] = [
            dict(
                probe_nm=r,
                reference_count=counts[r],
                python=check_endpoint(state, Fraction(r), backend='python'),
                rust=check_endpoint(state, Fraction(r), backend='rust'),
            )
            for r in row['critical_radius_nm']
        ]
    return dict(
        schema='topomt.benchlab.four-window-dfnd/1',
        unit='nm**3',
        input_sha256=INPUT_SHA,
        protocol_sha256=PROTOCOL_SHA,
        reference_sha256=REFERENCE_SHA,
        profiles=profiles,
        extinction_sha256=sha256(raw).hexdigest(),
        extinction_checks=checks,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    serialized = (json.dumps(study(), sort_keys=True, indent=1) + '\n').encode()
    args.output.write_bytes(
        gzip.compress(serialized, mtime=0)
        if args.output.suffix == '.gz'
        else serialized
    )
