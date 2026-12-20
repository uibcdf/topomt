"""Measure how a distal constriction affects inferred junction boundaries."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from typing import TypedDict

from devtools.benchlab import unequal_junction as junction
from devtools.benchlab.bend_section_reference import CellSections
from devtools.benchlab.chamber_boundary_area import area_bounds
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.shape_study import locate
from devtools.benchlab.slab_exits import SlabExits
from devtools.reference_validator.model import Box, Model, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate

CASE = junction.LAB / 'junction_with_narrow_arm'
INPUT = 'dc19b5071659d14c1aa0d4063502f8bb458dcb25052c111264868011cfbe7d40'
PROTOCOL = 'fc496a4774b6bd52027bd96b2253c6f1c1b9b1053b512a16efa2913d518006a0'
BASE = '9b925acea4bd0845e0dfba3df28472799b071e18272e9789d459f525db678c30'
NORMAL = (1, 0, 0)


class SectionArea(TypedDict):
    """Free area interval and connected piece count on one section."""

    area_nm2: list[str]
    pieces: int


def fixture() -> tuple[Model, Model, dict, dict, set]:
    """Change only the four radii declared in the matched input."""
    raw = (CASE / 'input_v1.json').read_bytes()
    if (
        sha256(raw).hexdigest() != INPUT
        or sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL
    ):
        raise ValueError('Changed narrow-arm input or protocol')
    spec = json.loads(raw)
    if spec['base_input_sha256'] != junction.INPUT:
        raise ValueError('Changed baseline input')
    base, config, holes = junction.fixture(spec['base'])
    spacing = F(config['spacing_nm'])
    centers = {point([i * spacing for i in site]) for site in spec['enlarged_sites']}
    if not centers <= {a.center for a in base.atoms}:
        raise ValueError('A proposed wall atom is absent')
    atoms = tuple(
        replace(a, radius=F(spec['atom_radius_nm'])) if a.center in centers else a
        for a in base.atoms
    )
    return (
        base,
        replace(base, atoms=atoms, source_sha256=record_digest([base.digest, INPUT])),
        spec,
        config,
        holes,
    )


def check_intervention(base: Model, changed: Model, spec: dict) -> dict:
    """Prove the altered balls cannot reach the reference zone or openings."""
    name = spec['base']
    _, config, holes = junction.fixture(name)
    support = junction.check_geometry(name, changed, config, holes)
    box = junction._box(support['box_nm'])
    if (
        base.domain != changed.domain
        or base.probe != changed.probe
        or not isinstance(changed.domain, Box)
    ):
        raise ValueError('Different hull or probe')
    opening_faces = {
        (axis, coordinate)
        for tip in support['tips_nm'].values()
        for axis, coordinate in enumerate(junction._point(tip))
        if coordinate in (changed.domain.lower[axis], changed.domain.upper[axis])
    }
    if len(opening_faces) != len(support['tips_nm']):
        raise ValueError('Expected each opening on a different hull face')
    modified = []
    for old, new in zip(base.atoms, changed.atoms, strict=True):
        if (old.source_id, old.center) != (new.source_id, new.center):
            raise ValueError('The intervention moved an atom')
        if old == new:
            continue
        reach = new.radius + changed.probe
        gap2 = sum(
            max(lo - x, x - hi, F(0)) ** 2
            for lo, x, hi in zip(box.lower, new.center, box.upper, strict=True)
        )
        opening_gap = min(abs(new.center[i] - q) for i, q in opening_faces)
        if old.radius >= new.radius or gap2 <= reach**2 or opening_gap <= reach:
            raise ValueError(
                'An altered ball reaches the reference voxel or an opening face'
            )
        modified.append(new)
    if len(modified) != 4:
        raise ValueError('Expected the four modified wall atoms')
    (plane,) = {a.center[0] for a in modified}
    (reach,) = {a.radius + changed.probe for a in modified}
    center = junction._point(support['center_nm'])
    return dict(
        changed_atom_ids=sorted(a.source_id for a in modified),
        expanded_radius_nm=str(reach),
        plane_nm=str(plane),
        distance_to_junction_nm=str(abs(center[0] - plane)),
    )


def sections(base, changed, models, spec, plane) -> dict[str, dict[str, SectionArea]]:
    """Verify connected sections and bound the observed area minimum."""
    rows: dict[str, dict[str, SectionArea]] = {}
    for x in map(F, spec['section_coordinates_nm']):
        section = tuple(
            point((x, y, z))
            for y, z in product(
                (base.domain.lower[1], base.domain.upper[1]),
                (base.domain.lower[2], base.domain.upper[2]),
            )
        )
        row: dict[str, SectionArea] = {}
        for label, model in (('base', base), ('narrow', changed)):
            cut = models[label].cut(point((x, 0, 0)), NORMAL)
            lo, hi = area_bounds(model, section, depth=11)
            if len(cut.parts) != 1 or lo <= 0:
                raise ValueError('Review the section connectivity or numerical bound')
            row[label] = dict(area_nm2=[str(lo), str(hi)], pieces=len(cut.parts))
        rows[str(x)] = row
    neck = rows[plane]
    _, hi = map(F, neck['narrow']['area_nm2'])
    if hi >= F(neck['base']['area_nm2'][0]) or any(
        hi >= F(row['narrow']['area_nm2'][0]) for x, row in rows.items() if x != plane
    ):
        raise ValueError('The sampled area intervals do not resolve the constriction')
    return rows


def compare(baseline, prediction, score, reference):
    """Match gates by physical anchor name and compare their signed levels."""
    result: dict[str, dict[str, dict]] = {}
    old_names = {
        name: int(key) for key, name in baseline['score']['opening_names'].items()
    }
    new_names = {name: int(key) for key, name in score['opening_names'].items()}
    x = F(reference['intervention']['plane_nm'])
    for cut, old in baseline['prediction']['spatial'].items():
        result[cut] = {}
        for step, grid in old['grids'].items():
            current = prediction['spatial'].get(cut, {}).get('grids', {}).get(step)
            if current is None or 'box_nm' not in current:
                result[cut][step] = dict(status='unresolved')
                continue
            gates = {}
            for name in old_names:
                a = grid['gates'][str(old_names[name])]
                b = current['gates'][str(new_names[name])]
                if a['normal'] != list(b['normal']):
                    gates[name] = dict(status='different_normal')
                    continue
                p, q = F(a['gate_nm']), F(b['gate_nm'])
                gates[name] = dict(
                    base_nm=str(p), narrow_nm=str(q), shift_nm=str(q - p)
                )
                if name == 'west':
                    gates[name]['distance_to_neck_nm'] = str(
                        abs(q - b['normal'][0] * x)
                    )
            result[cut][step] = dict(status='connected', gates=gates)
    return result


def _read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def main() -> None:
    """Run one bounded stage with its own resource budget and receipt."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        'stage', choices=('base-proof', 'reference', 'prediction', 'score')
    )
    parser.add_argument('scratch', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    base, model, spec, config, holes = fixture()
    base_path = args.scratch / 'base.proof.json.gz'
    proof_path = args.scratch / 'narrow.proof.json.gz'
    ref_path = args.scratch / 'narrow.reference.json.gz'
    prediction_path = args.scratch / f'narrow.{args.backend}.prediction.json.gz'
    if args.stage == 'base-proof':
        _write(base_path, topology_certificate(base))
        return
    if args.stage == 'reference':
        intervention = check_intervention(base, model, spec)
        proof = topology_certificate(model)
        reference = junction.reference(spec['base'], model, proof, config, holes)
        models = dict(
            base=CellSections(base, _read(base_path)), narrow=CellSections(model, proof)
        )
        reference.update(
            intervention=intervention,
            sections=sections(base, model, models, spec, intervention['plane_nm']),
        )
        _write(ref_path, reference)
        _write(proof_path, proof)
        return
    data, graph, mouths, baseline = junction.native(model, args.backend)
    slab = SlabExits(model, lambda p: _opening(graph, locate(data, p)))
    if args.stage == 'prediction':
        checker = CellSections(model, _read(proof_path))
        spatial = junction.spatial(model, graph, mouths, baseline, slab, checker)
        _write(prediction_path, dict(baseline=baseline, spatial=spatial))
        return
    reference = _read(ref_path)
    raw = (junction.CASE / 'observations_v1.json.gz').read_bytes()
    if sha256(raw).hexdigest() != BASE:
        raise ValueError('Changed original junction observations')
    original = json.loads(gzip.decompress(raw))['cases'][spec['base']]
    prediction = _read(prediction_path)
    if json.loads(json.dumps(baseline, sort_keys=True)) != prediction['baseline']:
        raise ValueError('Changed native graph before scoring')
    scores = junction.score(
        model, data, graph, baseline, prediction['spatial'], slab, reference
    )
    displacement = compare(original, prediction, scores, reference)
    _write(
        args.scratch / f'narrow.{args.backend}.score.json.gz',
        dict(score=scores, displacement=displacement),
    )


if __name__ == '__main__':
    main()
