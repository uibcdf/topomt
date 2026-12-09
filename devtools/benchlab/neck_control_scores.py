"""Score frozen chamber boundaries by arm and across two Delaunay tessellations."""

import argparse
import gzip
import json
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.chamber_lineage_evaluation import _read, inside_components
from devtools.benchlab.four_window_chamber_study import _agree
from devtools.benchlab.junction_profiles import (
    _box,
    _can_overlap,
    _clipped_power_cells,
    _integral,
    _supports,
    free_volume_partition,
)
from devtools.benchlab.neck_control_predictions import (
    INPUT,
    PROTOCOL,
    STATES,
    config,
    model,
)
from devtools.benchlab.neck_control_reference import PREDICTIONS, landmarks, sections
from devtools.benchlab.probe_access_volumes import (
    _clip,
    _domain,
    native_data,
)
from devtools.benchlab.unequal_necks import _bounds
from devtools.reference_validator.model import Box
from devtools.reference_validator.verify._interval import _exact
from topomt import pyunitwizard as puw
from topomt.dfnd.core.probe_regions import ProbeAtlas


def _bounds_of(interval):
    return _bounds(interval.lower, interval.upper)


def carrier_mask(region_ids: list, groups: dict) -> set | None:
    """Translate a support into whole carrier IDs, withholding any partial selection."""
    ids = set(region_ids)
    if not ids <= set().union(*groups.values()):
        raise ValueError('Open support includes a region from another cut')
    if any(ids & group and not group <= ids for group in groups.values()):
        return None
    return {k for k, v in groups.items() if v <= ids}


def _carrier_inputs(data, supports):
    graph = data.dfn.region_graph
    groups = {
        c['tetrahedron_id']: set(c['region_ids'])
        for c in graph['cells']
        if c['region_ids']
    }
    carriers = {
        c['tetrahedron_id']: tuple(c['atom_indices'])
        for c in graph['cells']
        if c['region_ids']
    }
    masks = {k: carrier_mask(ids, groups) for k, ids in supports.items()}
    return carriers, masks, groups


def _component_checks(source, box, predicted, ref, base):
    chosen = {
        r['probe_nm']: r['chosen_ids']
        for r in predicted.get('lineage', {}).get('rows', [])
    }
    rows = []
    for native, truth in zip(predicted['cuts'], ref['cuts'], strict=True):
        r = native['probe_nm']
        hull, center = truth['hull'], truth['central']
        cut = replace(source, probe=Fraction(r))
        if (
            r != truth['probe_nm']
            or native['model_sha256'] != hull['model_sha256']
            or cut.digest != hull['model_sha256']
            or replace(cut, domain=box).digest != center['model_sha256']
        ):
            raise ValueError('Different models for selection and physical validation')
        row = dict(
            probe_nm=r,
            incidence_agrees=sorted(native['incidence'])
            == sorted(map(len, hull['incidence'].values())),
            central_regions=center['regions'],
            central_volume_nm3=center['volume_nm3'],
        )
        if r in chosen and not center['openings']:
            data = base.at_probe(puw.quantity(r, 'nm'), backend='python', workers=1)
            if data.dfn.parameters['result_key'] != native['result_key']:
                raise ValueError('Wrong closed graph')
            actual = inside_components(
                cut, data.dfn.region_graph, box, central_openings=center['openings']
            )
            row.update(
                chosen=chosen[r],
                inside=actual,
                identity_agrees=chosen[r] == actual
                and len(actual) == center['regions'],
            )
        rows.append(row)
    return rows


def _score_sections(
    state, source, carriers, masks, reference, tie_masks
) -> tuple[dict, dict]:
    partition = {}
    for name, (zone, arm, central) in sections(state, source).items():
        volume, by_carrier = free_volume_partition(source, carriers, section=zone)
        truth = reference[name]
        if (
            central != truth['central']
            or arm != truth['arm']
            or not _agree(_bounds_of(volume), truth['volume_nm3'])
        ):
            raise ValueError(f'Physical volume differs in {state} {name}')
        partition[name] = (arm, central, by_carrier)
    scores: dict[str, dict] = {}
    for method, mask in masks.items():
        if mask is None:
            scores[method] = dict(status='unresolved_split_carriers')
            continue
        by_section = {}
        arms: dict[str, dict] = {}
        for name, (arm, central, parts) in partition.items():
            selected = sum((v for i, v in parts.items() if i in mask), _exact(0))
            captured = selected if central else _exact(0)
            missed = (
                sum((v for i, v in parts.items() if i not in mask), _exact(0))
                if central
                else _exact(0)
            )
            excess = _exact(0) if central else selected
            by_section[name] = _bounds_of(selected)
            group = arms.setdefault(
                arm, dict(captured=_exact(0), missed=_exact(0), excess=_exact(0))
            )
            for k, v in [
                ('captured', captured),
                ('missed', missed),
                ('excess', excess),
            ]:
                group[k] += v
        total = {
            k: sum((v[k] for v in arms.values()), _exact(0))
            for k in ('captured', 'missed', 'excess')
        }
        total['error'] = total['missed'] + total['excess']
        scores[method] = dict(
            status='measured',
            selected_in_section_nm3=by_section,
            by_arm_nm3={
                arm: {k: _bounds_of(v) for k, v in values.items()}
                for arm, values in arms.items()
            },
            total_nm3={k: _bounds_of(v) for k, v in total.items()},
        )
    ties = {}
    for region, mask in tie_masks.items():
        if mask is None:
            ties[region] = dict(status='unresolved_split_carriers')
            continue
        inside, outside = _exact(0), _exact(0)
        for _, central, parts in partition.values():
            value = sum((parts[t] for t in mask), _exact(0))
            if central:
                inside += value
            else:
                outside += value
        ties[region] = dict(
            status='measured',
            inside_nm3=_bounds_of(inside),
            outside_nm3=_bounds_of(outside),
        )
    return scores, ties


def _common_overlay(base, extended, left, right):
    """Integrate pairwise carrier intersections in the identical free space of the old hull."""
    assert isinstance(base.domain, Box)
    if (
        base.probe != extended.probe
        or extended.atoms[: len(base.atoms)] != base.atoms
        or any(
            a.center[0] - base.domain.upper[0] <= a.radius + base.probe
            for a in extended.atoms[len(base.atoms) :]
        )
    ):
        raise ValueError(
            'The common domain requires pointwise identical probe clearance signs'
        )
    atlas = ProbeAtlas(
        [a.center for a in extended.atoms],
        [a.radius for a in extended.atoms],
        extended.probe,
    )
    first = _supports(extended, atlas, left, None)
    second = _supports(extended, atlas, right, None)
    possible = {
        a: [b for b in right if _can_overlap(first[a][0], second[b][0])] for a in left
    }
    hull = _domain(extended, atlas.scale, base.domain)
    joint = defaultdict(lambda: _exact(0))
    for i, raw in _clipped_power_cells(atlas, hull):
        if not raw:
            continue
        box = _box(raw)
        for a, (left_box, planes, _) in first.items():
            if not _can_overlap(box, left_box):
                continue
            part = _clip(raw, planes)
            if not part:
                continue
            for b in possible[a]:
                if _can_overlap(box, second[b][0]):
                    both = _clip(part, second[b][1])
                    geometric, value = _integral(
                        both, atlas.scale, extended.atoms[i], extended.probe
                    )
                    if geometric:
                        joint[a, b] += value
    # The two independent partitions include dry portions of carriers. Their
    # free-volume marginals must both be recovered by the intersections.
    for axis, (source, carriers) in enumerate(((base, left), (extended, right))):
        _, expected = free_volume_partition(source, carriers, section=base.domain)
        for carrier, volume in expected.items():
            observed = sum(
                (v for ids, v in joint.items() if ids[axis] == carrier), _exact(0)
            )
            if not _agree(_bounds_of(observed), _bounds_of(volume)):
                raise ValueError('Overlay fails a common-hull volume marginal')
    return joint


def evaluate(reference_file: Path) -> dict:
    """Compare fixed supports to all-atom sections and measure remote-mouth sensitivity."""
    predicted = _read('neck_predictions_v1.json.gz', PREDICTIONS)
    raw = reference_file.read_bytes()
    refs = json.loads(gzip.decompress(raw))
    if (
        refs['predictions_sha256'] != PREDICTIONS
        or refs['input_sha256'] != INPUT
        or refs['protocol_sha256'] != PROTOCOL
    ):
        raise ValueError('Reference and predictions belong to different experiments')
    states = {}
    meshes = {}
    radius = config()['probe_radii_nm'][0]
    for state in STATES:
        p = predicted['states'][state]
        ref = refs['states'][state]
        source = model(state, radius)
        open_graph = native_data(source, backend='python')
        if open_graph.dfn.parameters['result_key'] != p['cuts'][0]['result_key']:
            raise ValueError('Wrong open graph for evaluation')
        box, _, _ = landmarks(state, source)
        checks = _component_checks(source, box, p, ref, open_graph)
        states[state] = dict(status=p['status'], checks=checks, scores={})
        if p['status'] == 'selected':
            carriers, masks, groups = _carrier_inputs(open_graph, p['supports'])
            ties = {
                i: carrier_mask([i], groups) for i in p['lineage']['selection']['ties']
            }
            states[state]['scores'], states[state]['tie_truth'] = _score_sections(
                state, source, carriers, masks, ref['sections'], ties
            )
            meshes[state] = (source, carriers, masks)
    mirror = {}
    if 'baseline' in meshes and 'long_arm' in meshes:
        base, left, left_masks = meshes['baseline']
        extended, right, right_masks = meshes['long_arm']
        weights = _common_overlay(base, extended, left, right)
        for method, old in left_masks.items():
            new = right_masks[method]
            if old is None or new is None:
                mirror[method] = dict(status='unresolved_split_carriers')
                continue
            lost = sum(
                (v for (a, b), v in weights.items() if a in old and b not in new),
                _exact(0),
            )
            gained = sum(
                (v for (a, b), v in weights.items() if a not in old and b in new),
                _exact(0),
            )
            mirror[method] = dict(
                status='measured',
                lost_nm3=_bounds_of(lost),
                gained_nm3=_bounds_of(gained),
                symmetric_difference_nm3=_bounds_of(lost + gained),
                extension_nm3=states['long_arm']['scores'][method][
                    'selected_in_section_nm3'
                ]['east_extension'],
            )
    return dict(
        schema='topomt.benchlab.neck-controls.scores/1',
        unit='nm**3',
        predictions_sha256=PREDICTIONS,
        reference_sha256=sha256(raw).hexdigest(),
        states=states,
        baseline_vs_long_arm=mirror,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(evaluate(args.reference), indent=1, sort_keys=True) + '\n'
    )
