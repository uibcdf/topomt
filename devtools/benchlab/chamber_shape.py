"""Compare the same staggered chamber supports across meshes and window choices."""

from dataclasses import replace
from fractions import Fraction as F
from functools import reduce
from time import perf_counter

import numpy as np

from devtools.benchlab import cut_membership as cuts
from devtools.benchlab import local_moments as moments
from devtools.benchlab import moment_flux as flux
from devtools.benchlab import shape_study as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_boundary_sections import _nearby
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.regional_moments import common
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify.geometry import contains, volume
from topomt._ackredit import attributed

SOURCE = 'c9a0b8b25d57e78f8253b1cd9182fda41006da6a2aea7f9c177211793c8adb14'


def source_for(variant: str) -> dict:
    """Check every joint assignment against the original attachment tests."""
    prior = _read(cuts.CASE / 'cut_membership_v1.json.gz', SOURCE)['cases'][variant]
    spec = cuts.inputs(variant)
    names, _ = cuts.clips(spec['partition'])
    families = cuts.alternatives(spec, names)
    for name, group in families.items():
        expected = prior['families'][name]['cuts']
        if {
            k: {owner: sorted(ids) for owner, ids in v.items()}
            for k, v in group.items()
        } != {
            k: {owner: row['clips'] for owner, row in v.items()}
            for k, v in expected.items()
        }:
            raise ValueError('Changed partition')
    return prior


def _sum(rows):
    return reduce(flux.add, rows, moments.bounds.ZERO)


def _by_carrier(model, graph, data, group, cache):
    coords = {atom.source_id: atom.center for atom in model.atoms}
    cells = {c['tetrahedron_id']: c for c in graph['cells']}
    tids = sorted({graph['nodes'][i]['tetrahedron_id'] for i in group})
    totals = []
    baseline = []
    for tid in tids:
        cell = cells[tid]
        if not set(cell['region_ids']).issubset(group):
            raise ValueError('Selection splits a carrier')
        corners = tuple(coords[i] for i in cell['atom_indices'])
        domain = Tetrahedron(corners)
        nearby = _nearby(model, corners, model.probe)
        # The key includes every ball that can reach the closed bounding
        # box. A different carrier or relevant insertion forces integration.
        key = (domain, nearby, model.probe)
        if key not in cache:
            cache[key] = flux.integrate(replace(model, domain=domain, atoms=nearby))
        totals.append(cache[key])
        barycenter = [float(sum(axis) / 4) for axis in zip(*corners, strict=True)]
        baseline.append(
            dict(
                tid=tid,
                barycenter_nm=barycenter,
                full_nm3=float(volume(domain)),
                residence_nm=data.network.tetra_residence_centers[tid].tolist(),
            )
        )
    return _sum(totals), baseline


def collect(
    variant: str, name: str, source: dict, cache: dict, *, only: str | None = None
) -> dict:
    """Reintegrate wet carriers once per distinct local steric model."""
    spec = cuts.inputs(variant)['partition']
    _, boxes = cuts.clips(spec)
    model = (
        cuts.branch_mesh.models(name)[0]
        if variant == 'tight'
        else cuts.reserve(tighter_north=False)
    )
    data = native_data(model, backend='python')
    graph = data.dfn.region_graph
    saved = source['meshes'][name]
    members, mouths = cuts._contraction(model, graph, spec, boxes)
    key = data.dfn.parameters['result_key']
    if (
        saved['model_sha256'] != model.digest
        or saved['key'] != key
        or saved['members'] != members
        or saved['mouths'] != mouths
    ):
        raise ValueError('Frozen mesh or terminal assignment changed')
    groups = {}
    for label, ids in members.items():
        if only is not None and label != only:
            continue
        values, baseline = _by_carrier(model, graph, data, ids, cache)
        moments.bounds.require_width(values, flux.LIMIT)
        expected = cuts._interval(saved['clips_nm3'][label])
        if not cuts.agree(values[0], expected) or values[0].lower <= 0:
            raise ArithmeticError('Wet aggregate differs from prior volume')
        groups[label] = dict(
            members=ids, moments=moments._store(values), carriers=baseline
        )
    if not groups:
        raise ValueError('Missing physical support')
    return dict(key=key, model_sha256=model.digest, groups=groups)


def _baseline(groups, labels):
    # A carrier with several wet regions contributes once in each comparator.
    rows = [r for label in labels for r in groups[label]['carriers']]
    xyz = np.array([r['residence_nm'] for r in rows])
    centered = xyz - xyz.mean(axis=0)
    values = np.linalg.eigvalsh(centered.T @ centered / len(rows))
    return dict(
        n_carriers=len(rows),
        carrier_center_nm=np.average(
            [r['barycenter_nm'] for r in rows],
            axis=0,
            weights=[r['full_nm3'] for r in rows],
        ).tolist(),
        point_center_nm=xyz.mean(axis=0).tolist(),
        point_spread_nm=np.sqrt(np.maximum(0, values[::-1])).tolist(),
    )


def _families(source):
    return {
        name: {
            key: {owner: '+'.join(sorted(row['clips'])) for owner, row in part.items()}
            for key, part in family['cuts'].items()
        }
        for name, family in source['families'].items()
    }


@attributed('dfnd', route='benchlab')
def chamber(variant: str) -> dict:
    """Compare complete chamber and arm assignments without selecting a winner."""
    source = source_for(variant)
    model = cuts.reserve(tighter_north=variant == 'tight')
    data = native_data(model, backend='python')
    _, boxes = cuts.clips(cuts.inputs(variant)['partition'])
    cache: dict = {}
    meshes = {}
    for name in ['original', *(n for n in source['meshes'] if n != 'original')]:
        start, previous = perf_counter(), len(cache)
        meshes[name] = collect(variant, name, source, cache)
        print(
            name,
            len(cache) - previous,
            'new integrals',
            round(perf_counter() - start, 3),
            flush=True,
        )
    start = perf_counter()
    direct = {}
    combined = {}
    witnesses = {}
    for name, box in boxes.items():
        raw = flux.integrate(cuts._clipped(model, box))
        direct[name] = moments._store(raw)
        group = [
            moments._load(row['groups'][name]['moments']) for row in meshes.values()
        ]
        combined[name] = common(raw, *group)
        if not cuts.agree(
            combined[name][0], cuts._interval(source['clips'][name]['volume_nm3'])
        ):
            raise ArithmeticError('Common volume differs from the box reference')
        members = meshes['original']['groups'][name]['members']
        anchor = study.witness(model, data, members[0])
        if not contains(box, point(list(map(F, anchor['point_nm'])))):
            raise ValueError('Original witness outside measured box')
        witnesses[name] = anchor
    print('box controls', round(perf_counter() - start, 3), flush=True)
    families = _families(source)
    supports = {}
    for part in families['all'].values():
        for tag in part.values():
            if tag in supports:
                continue
            labels = tag.split('+')
            raw = _sum(combined[k] for k in labels)
            obs = study.observation(model, data, raw, boxes=[boxes[k] for k in labels])
            baselines = {
                mesh: _baseline(row['groups'], labels) for mesh, row in meshes.items()
            }
            supports[tag] = dict(
                clips=labels, moments=moments._store(raw), **obs, baselines=baselines
            )
        common(
            _sum(combined.values()),
            _sum(moments._load(supports[tag]['moments']) for tag in part.values()),
        )
    return dict(
        source_sha256=SOURCE,
        meshes=meshes,
        direct=direct,
        witnesses=witnesses,
        families=families,
        supports=supports,
    )


SHAPE_INPUTS = {
    'tight': '7a2fe2636232e37310bb20642e5a5d35d07459db0469a59cfac0dd86b0320d9e',
    'wide': '2dbfbc9c10d384eef5ac00819d5dbb712f9bc5366a46be5175166d6b8ad061a2',
}


def recheck(variant: str) -> dict:
    """Recheck all fixed supports on the original graph without reintegration."""
    digest = SHAPE_INPUTS[variant]
    archive = _read(cuts.CASE / f'shape_{variant}_v1.json.gz', digest)
    saved = archive['results']
    model = cuts.reserve(tighter_north=variant == 'tight')
    data = native_data(model, backend='python')
    original = saved['meshes']['original']
    if (
        archive['protocol_sha256'] != study.PROTOCOL
        or saved['source_sha256'] != SOURCE
        or original['model_sha256'] != model.digest
        or original['key'] != data.dfn.parameters['result_key']
    ):
        raise ValueError('Changed chamber inputs')
    _, boxes = cuts.clips(cuts.inputs(variant)['partition'])
    for tag, box in boxes.items():
        prior = saved['witnesses'][tag]
        anchor = study.witness(model, data, prior['node'])
        if anchor != prior or not contains(
            box, point(list(map(F, anchor['point_nm'])))
        ):
            raise ValueError('Changed chamber witness or support')
    locations = {}
    for tag, row in saved['supports'].items():
        raw = moments._load(row['moments'])
        clips = [boxes[k] for k in row['clips']]
        obs = study.observation(model, data, raw, boxes=clips)
        study.agree([row['shape'], obs['shape']])
        if row['shape']['center_nm'] != obs['shape']['center_nm']:
            raise ValueError('Changed centroid enclosure')
        locations[tag] = obs['location']
    return dict(
        archive_sha256=digest,
        key=original['key'],
        boxes_nm={
            tag: [list(map(str, box.lower)), list(map(str, box.upper))]
            for tag, box in boxes.items()
        },
        locations=locations,
    )


@attributed('dfnd', route='benchlab')
def seams() -> dict:
    """Retain the new location test separately from the frozen shape archives."""
    return {variant: recheck(variant) for variant in SHAPE_INPUTS}
