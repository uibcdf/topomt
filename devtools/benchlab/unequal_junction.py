"""Compare frozen graph and section predictions on the reserved junction pair."""

import argparse
import gzip
import json
from fractions import Fraction as F
from functools import cache, partial
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab import y_cut_extent as geometry
from devtools.benchlab.atomic_junction_reference import (
    LAB,
    lattice_model,
    vacancy_corridors,
    vacancy_cut,
    vacant_sites,
)
from devtools.benchlab.bend_section_reference import CellSections
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.channel_junction_extent import extent
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _check_model, _sum, native_result
from devtools.benchlab.regional_volumes import regional_volumes
from devtools.benchlab.shape_study import locate
from devtools.benchlab.slab_exits import SlabExits
from devtools.benchlab.y_common_planes import shared_pair
from devtools.benchlab.y_cut_study import SPACINGS, _mean, _volume
from devtools.reference_validator.model import Box, Model, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _exact, _outward
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import contains
from topomt._ackredit import attributed
from topomt.dfnd._component_graph import _incidence
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.data import DFNDData

CASES = ('unequal_arm_junction', 'matched_lattice_bend')
CASE = LAB / CASES[0]
INPUT = 'f6c3c16b466c9557bc3482a889b5b66a4df1384a6b217759832fb8ae37b80c1e'
PROTOCOL = '0a41dbb80612e76a39e876f55b1f55f8a28969364730e9efe5cafb97705299e8'


def fixture(case: str) -> tuple[Model, dict, set]:
    """Build the two atomic models with the full lattice source IDs."""
    raw = (CASE / 'input_v1.json').read_bytes()
    if (
        sha256(raw).hexdigest() != INPUT
        or sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL
    ):
        raise ValueError('Changed reserved junction protocol or input')
    design = json.loads(raw)
    vacancies = vacant_sites(
        [[design['origin'], design['tips'][n]] for n in design['corridors'][case]]
    )
    model = lattice_model(design, vacancies, record_digest([INPUT, case]))
    return model, design, vacancies


def check_geometry(case: str, model: Model, design: dict, vacancies: set) -> dict:
    """Verify the axial paths, local outlet incidence and construction voxel."""
    scale = F(design['spacing_nm'])
    corner = tuple(design['origin'])
    ends = {n: tuple(design['tips'][n]) for n in design['corridors'][case]}
    graph, diagonals = vacancy_corridors(model, vacancies, scale)
    parts = vacancy_cut(graph, [corner], ends)
    if (
        {tuple(piece['mouths']) for piece in parts} != {(k,) for k in ends}
        or any(piece['junctions'] != [0] for piece in parts)
        or len(parts) != len(ends)
    ):
        raise ValueError('Unexpected reference arm partition')
    center = tuple(v * scale for v in corner)
    tips = {n: tuple(x * scale for x in site) for n, site in ends.items()}
    return dict(
        center_nm=list(map(str, center)),
        tips_nm={n: list(map(str, p)) for n, p in tips.items()},
        box_nm=[
            list(map(str, (x + sign * scale / 2 for x in center))) for sign in (-1, 1)
        ],
        cut_pieces=parts,
        blocked_diagonal_contacts=diagonals,
        shortest_arm_nm=str(
            min(
                sum(abs(a - b) for a, b in zip(center, tip, strict=True))
                for tip in tips.values()
            )
        ),
    )


def reference(case: str, model: Model, proof: dict, design: dict, holes: set) -> dict:
    """Verify the physical inventory and anchors independently of DFND."""
    receipt = check_geometry(case, model, design, holes)
    checked = CheckedTopology(model, proof)
    anchors = {n: _point(p) for n, p in receipt['tips_nm'].items()}
    anchors['center'] = _point(receipt['center_nm'])
    result = checked.query_anchors(anchors=anchors, pairs=[])
    locations = result['locations']
    openings = {n: locations[n]['boundary_patch_id'] for n in receipt['tips_nm']}
    if (
        len(set(openings.values())) != len(openings)
        or None in openings.values()
        or checked.result['n_boundary_patches'] != len(openings)
        or checked.result['n_components'] != 1
        or None in {v['region_id'] for v in locations.values()}
    ):
        raise ValueError('Review the independent junction inventory')
    return dict(
        receipt, model=model.digest, certificate=record_digest(proof), openings=openings
    )


def _point(values):
    return point(list(map(F, values)))


def _box(record):
    return Box(*map(_point, record))


def _intersection(a, b):
    lo = point(list(map(max, a.lower, b.lower)))
    hi = point(list(map(min, a.upper, b.upper)))
    return Box(lo, hi) if all(x < y for x, y in zip(lo, hi, strict=True)) else None


def _section_prediction(model, graph, cut, mouths, slab, bounds, sections):
    """Infer three spatial cut planes from the native arm labels and free bounds."""
    (ids,) = cut['zones']
    positions = {n['id']: _point(n['witness_nm']) for n in graph['nodes']}
    arm_ids = {
        r['mouths'][0]: set(r['regions']) for r in cut['residual'] if r['mouths']
    }
    center = _mean(positions, ids)
    terminals = {k: _mean(positions, seeds) for k, seeds in mouths.items()}
    directions = geometry.directions(center, terminals)
    if directions is None:
        return dict(status='ambiguous_axes', grids={})
    offsets = {a.source_id: i for i, a in enumerate(model.atoms)}
    grids = {}
    for label, step in SPACINGS.items():
        gates = {}
        for opening in graph['openings']:
            key = opening['id']
            n = directions[key]
            axis = next(i for i, sign in enumerate(n) if sign)
            h = min(
                n[axis] * model.atoms[offsets[i]].center[axis]
                for pid in opening['patch_ids']
                for i in graph['patches'][pid]['atom_indices']
            )
            other = max(
                bounds[j][axis][1].upper if n[axis] > 0 else -bounds[j][axis][0].lower
                for j in bounds.keys() - arm_ids[key]
            )
            gates[key] = dict(
                normal=n,
                other_nm=str(other),
                opening_nm=str(h),
                **shared_pair(other, h, step, partial(sections, n)),
            )
        box, row = geometry.reconstruction(slab, gates)
        if box is not None:
            row['box_nm'] = [list(map(str, p)) for p in (box.lower, box.upper)]
        grids[label] = dict(gates=gates, **row)
    return dict(status='sampled', grids=grids)


@attributed('dfnd', route='benchlab', retain=False)
def native(
    model: Model, backend: Literal['python', 'rust']
) -> tuple[DFNDData, dict, dict, dict]:
    """Build the public map and run the graph-only inference before evaluation."""
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    data = topo.dfnd
    _check_model(data, model)
    graph = data.dfn.region_graph
    public = dict(_check_public(topo, graph))
    if len(graph['components']) != 1:
        raise ValueError('Review finite component disagreement with the reference')
    adj, _, mouths = _incidence(graph, graph['components'][0])
    baseline = {
        'public': public,
        'query_key': data.dfn.parameters['result_key'],
        'graph_sha256': record_digest(graph),
        'regions': len(adj),
        'openings': len(mouths),
        'inference': extent(adj, mouths) if len(mouths) >= 3 else None,
    }
    return data, graph, mouths, baseline


def _errors(predicted, common, reference_volume):
    values = {}
    for name, value in (
        ('missed', reference_volume - common),
        ('excess', predicted - common),
    ):
        if value.upper < 0:
            raise ArithmeticError('Intersection exceeds a containing volume')
        interval = _outward(_exact(1000) * value, 80)
        values[name] = interval.clip(F(0), interval.upper)
    values['difference'] = values['missed'] + values['excess']
    return {f'{key}_A3': _volume(interval) for key, interval in values.items()}


def spatial(model, graph, mouths, baseline, slab, checker):
    """Freeze spatial predictions before reading the score geometry."""
    cut = baseline['inference']
    if cut is None or cut['initial'] is None:
        return {}
    candidates = {'initial': cut['initial'], **cut['thinned']}
    carriers = [c for c in graph['cells'] if c['region_ids']]
    if any(len(c['region_ids']) != 1 for c in carriers):
        return {k: dict(status='split_carrier', grids={}) for k in candidates}
    offsets = {a.source_id: i for i, a in enumerate(model.atoms)}
    bounds = {
        c['region_ids'][0]: geometry.free_bounds(
            slab.atlas, tuple(sorted(offsets[i] for i in c['atom_indices']))
        )
        for c in carriers
    }

    @cache
    def count(normal, height):
        return len(checker.cut(point([height * x for x in normal]), normal).parts)

    return {
        key: _section_prediction(model, graph, row, mouths, slab, bounds, count)
        for key, row in candidates.items()
    }


def score(model, data, graph, baseline, predictions, slab, reference_row):
    """Apply names and the reference volume only after saving predictions."""
    opening_names = {
        _opening(graph, locate(data, _point(p))): name
        for name, p in reference_row['tips_nm'].items()
    }
    if model.digest != reference_row['model']:
        raise ValueError('Reference belongs to a different steric model')
    count = len(reference_row['openings'])
    if (
        None in opening_names
        or len(opening_names) != count
        or baseline['openings'] != count
        or baseline['public'] != {'channel': 1, 'mouth': count}
    ):
        raise ValueError('Review public and independent opening inventory')
    cut = baseline['inference']
    result = dict(opening_names=opening_names, candidates={})
    if cut is None or cut['initial'] is None:
        return dict(
            result, status='no_terminal_triple' if cut is None else 'no_valid_cut'
        )
    target = _box(reference_row['box_nm'])
    center = _point(reference_row['center_nm'])
    reference_volume, inside = regional_volumes(model, graph, target)
    _, volumes = regional_volumes(model, graph)

    @cache
    def measure(box):
        return geometry.volume_nm3(slab, box) if box is not None else _exact(0)

    def d2(position):
        return sum((a - b) ** 2 for a, b in zip(position, center, strict=True))

    for key, candidate in {'initial': cut['initial'], **cut['thinned']}.items():
        (ids,) = candidate['zones']
        positions = {i: _point(graph['nodes'][i]['witness_nm']) for i in ids}
        mean = _mean(positions, ids)
        (labels,) = candidate['terminal_arms']
        row = dict(
            arms=sorted(opening_names[m] for m in labels),
            center_error_A=10 * float(d2(mean)) ** 0.5,
            farthest_witness_A=10 * float(max(map(d2, positions.values()))) ** 0.5,
            point_pass=d2(mean) <= F(1, 4) ** 2,
            witnesses_pass=max(map(d2, positions.values())) <= F(2, 5) ** 2,
            **_errors(
                _sum(volumes[i] for i in ids),
                _sum(inside[i] for i in ids),
                reference_volume,
            ),
            spatial={},
        )
        for grid, guess in predictions[key]['grids'].items():
            if 'box_nm' not in guess:
                continue
            box = _box(guess['box_nm'])
            row['spatial'][grid] = dict(
                contains_point=contains(box, center),
                **_errors(
                    measure(box), measure(_intersection(box, target)), reference_volume
                ),
            )
        result['candidates'][key] = row
    return dict(result, status='scored')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('stage', choices=('reference', 'prediction', 'score'))
    parser.add_argument('scratch', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    model, design, holes = fixture(args.case)
    proof_path = args.scratch / f'{args.case}.proof.json.gz'
    reference_path = args.scratch / f'{args.case}.reference.json.gz'
    prediction_path = args.scratch / f'{args.case}.{args.backend}.prediction.json.gz'
    if args.stage == 'reference':
        proof = topology_certificate(model)
        _write(reference_path, reference(args.case, model, proof, design, holes))
        _write(proof_path, proof)
    else:
        data, graph, mouths, baseline = native(model, args.backend)
        slab = SlabExits(model, lambda p: _opening(graph, locate(data, p)))
        if args.stage == 'prediction':
            proof = json.loads(gzip.decompress(proof_path.read_bytes()))
            checker = CellSections(model, proof) if baseline['inference'] else None
            prediction = spatial(model, graph, mouths, baseline, slab, checker)
            _write(prediction_path, dict(baseline=baseline, spatial=prediction))
        else:
            saved = json.loads(gzip.decompress(prediction_path.read_bytes()))
            if json.loads(json.dumps(baseline, sort_keys=True)) != saved['baseline']:
                raise ValueError('Changed baseline')
            ref = json.loads(gzip.decompress(reference_path.read_bytes()))
            _write(
                args.scratch / f'{args.case}.{args.backend}.score.json.gz',
                score(model, data, graph, baseline, saved['spatial'], slab, ref),
            )
