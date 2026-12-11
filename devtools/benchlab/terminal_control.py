"""Separate the terminal opening from the chamber window in a matched probe sweep."""

import argparse
import gzip
import json
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_boundary_sections import _radius_bracket
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.multiarm_chamber import CASE, _config, _plane, reserve
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.probe_radius_tree import probe_radius_tree
from devtools.benchlab.span_history import (
    RADII,
    _checked_mouths,
    _classify,
    _observe_on,
    _supports,
    _verify_protocol,
)
from devtools.benchlab.window_partition import _clip_points
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from topomt import pyunitwizard as puw

PROTOCOL = '9edeb99ce6d1b392d69ad1d48d17fcd102b5bf3c55be8e875221c54154ae8fba'
INPUT = '7bb42e77ce4084fc42528c1122e777b4a56262ddc71a8f95867c83156a005b5a'
ORIGINAL = '5f01ad664ba179b60fd03587177b0da8bd02986731735ca29fd514018e5c72d8'
CHECKS = {
    'original': ('65/512',),
    'edited': ('29/256', '127/1024', '65/512', '135/1024'),
}


def edited_model() -> Model:
    """Receive the fixed north collar edit and exclude any open-probe chamber change."""
    _verify_protocol()
    if (
        sha256((CASE / 'terminal_control_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The terminal control protocol changed')
    raw = (CASE / 'terminal_control_v1.json').read_bytes()
    cfg = json.loads(raw)
    base = reserve(tighter_north=True)
    parent = (CASE / 'tight_model_v1.json').read_bytes()
    if (
        sha256(raw).hexdigest() != INPUT
        or cfg['parent_model_sha256'] != sha256(parent).hexdigest()
        or json.loads(parent) != base.to_record()
    ):
        raise ValueError('The terminal edit or its parent changed')
    ids = set(cfg['source_ids'])
    selected = [a for a in base.atoms if a.source_id in ids]
    window = Fraction(_config()['window_locations_nm']['north'])
    old, new = Fraction(cfg['old_radius_nm']), Fraction(cfg['new_radius_nm'])
    if (
        len(selected) != 4
        or not 0 < new < old
        or any(
            a.radius != old or a.center[1] - window <= old + base.probe
            for a in selected
        )
    ):
        raise ValueError('The edit must lie beyond the open reference chamber')
    return replace(
        base,
        source_sha256=INPUT,
        atoms=tuple(
            replace(a, radius=new) if a.source_id in ids else a for a in base.atoms
        ),
    )


def _planes(base: Model) -> dict:
    if not isinstance(base.domain, Box):
        raise ValueError('This control requires the original box hull')
    cfg = _config()
    sections = dict(
        internal=Fraction(cfg['north_inner_plane_nm']),
        window=Fraction(cfg['window_locations_nm']['north']),
        terminal=base.domain.upper[1],
    )
    ranges = {}
    for name, y in sections.items():
        bounds = _radius_bracket(base, _plane(base.domain, 1, y))
        if bounds is None:
            raise ValueError('Unresolved north section')
        ranges[name] = list(map(str, bounds))
    return ranges


def signature(levels: list[list[dict]], *, mouths: bool = False) -> tuple:
    """Canonicalize the sampled component forest bottom-up, preserving multiplicity."""
    children: dict[int | None, list] = {}
    for index, rows in enumerate(levels):
        if not children.keys() <= {row['id'] for row in rows}:
            raise ValueError('A component parent is missing from the next cut')
        parents: dict[int | None, list] = defaultdict(list)
        for row in rows:
            if (row['parent'] is None) != (index == len(levels) - 1):
                raise ValueError('Only a root may lack a parent')
            parents[row['parent']].append(
                (
                    tuple(sorted(row['labels'])),
                    row['openings'] if mouths else 0,
                    tuple(sorted(children.get(row['id'], []))),
                )
            )
        children = parents
    return tuple(sorted(children.get(None, [])))


def _annotate(history: dict, tree: dict) -> list[list[dict]]:
    if [Fraction(c['probe_radius_nm']) for c in tree['levels']] != list(
        map(Fraction, reversed(history['radii_nm']))
    ) or len(tree['intervals']) != len(tree['levels']) - 1:
        raise ValueError('Tree and sweep must have the same sampled levels')
    levels = []
    for i, cut in enumerate(tree['levels']):
        r = str(Fraction(cut['probe_radius_nm']))
        row = history['cuts'][r]
        if row['result_key'] != cut['result_key']:
            raise ValueError('Span witnesses must belong to the same strict DFN')
        labels = defaultdict(list)
        labels[row['center_component']].append('center')
        for name, span in row['spans'].items():
            for piece in span['pieces'].values():
                labels[piece['hull_component']].append(name)
        if not labels.keys() <= {item['id'] for item in cut['regions']}:
            raise ValueError('A labeled component is missing')
        parents = {}
        if i < len(tree['intervals']):
            interval = tree['intervals'][i]
            for kind in ('regions', 'openings'):
                links = interval[kind]['links']
                targets = {row['id'] for row in tree['levels'][i + 1][kind]}
                if (
                    not interval[kind]['complete']
                    or sorted(v['larger_id'] for v in links)
                    != sorted(row['id'] for row in cut[kind])
                    or any(v['smaller_id'] not in targets for v in links)
                ):
                    raise ValueError('An unresolved inclusion prevents tree comparison')
            parents = {
                v['larger_id']: v['smaller_id'] for v in interval['regions']['links']
            }
        levels.append(
            [
                dict(
                    id=item['id'],
                    parent=parents.get(item['id']),
                    openings=len(item['opening_ids']),
                    labels=sorted(labels[item['id']]),
                )
                for item in cut['regions']
            ]
        )
    return levels


def _study(base: Model, history: dict) -> dict:
    if base.digest != history['source_sha256'] or history['radii_nm'] != list(RADII):
        raise ValueError('The history must use the matched model and all eight probes')
    tree = probe_radius_tree(
        native_data(base, backend='python'),
        puw.quantity([float(Fraction(r)) for r in RADII], 'nm'),
        backend='python',
    )
    return dict(planes_nm=_planes(base), levels=_annotate(history, tree), tree=tree)


def observe() -> dict:
    """Compare all sampled interior components, with and without opening counts."""
    base = reserve(tighter_north=True)
    variant = edited_model()
    previous = _read(CASE / 'span_history_v1.json.gz', ORIGINAL)
    updated = _observe_on(variant, _supports(base), RADII, PROTOCOL)
    if previous['supports_nm'] != updated['supports_nm']:
        raise ValueError('Both models require the same fixed spans')
    original = _study(base, previous)
    edited = _study(variant, updated)
    left, right = original['levels'], edited['levels']
    return dict(
        schema='topomt.benchlab.terminal-trees/1',
        protocol_sha256=PROTOCOL,
        input_sha256=INPUT,
        original=dict(**original, history_sha256=ORIGINAL),
        edited=dict(**edited, history=updated),
        same_interior=signature(left) == signature(right),
        same_with_openings=signature(left, mouths=True)
        == signature(right, mouths=True),
    )


def _check_cut(model: Model, row: dict, tree: dict, index: int) -> dict:
    """Verify the native partition and all incoming links at one receiving radius."""
    level = tree['levels'][index]
    if (
        model.digest != row['model_sha256']
        or level['result_key'] != row['result_key']
        or Fraction(level['probe_radius_nm']) != model.probe
    ):
        raise ValueError('Reference and native cut differ')
    checked = CheckedTopology(model, topology_certificate(model))
    receipt = checked.result
    anchors = {'center': point((0, 0, 0))}
    for prefix, cut in [
        ('at', level),
        ('from', tree['levels'][index - 1] if index else None),
    ]:
        if cut is None:
            continue
        for kind in ('regions', 'openings'):
            for item in cut[kind]:
                anchors[f'{prefix}:{kind}:{item["id"]}'] = point(
                    list(map(Fraction, item['witness_nm']))
                )
    pieces = {
        f'{key}:{region}': (span['arm'], piece)
        for key, span in row['spans'].items()
        for region, piece in span['pieces'].items()
    }
    for name, (_, piece) in pieces.items():
        anchors[name] = point(list(map(Fraction, piece['witness_nm'])))
    query = _clip_points(checked, anchors)
    regions = {
        r['id']: query[f'at:regions:{r["id"]}']['region_id'] for r in level['regions']
    }
    openings = {
        o['id']: query[f'at:openings:{o["id"]}']['boundary_patch_id']
        for o in level['openings']
    }
    patches = receipt['boundary_patches']
    reference = {
        r['region_id']: sorted(r['boundary_patch_ids']) for r in receipt['regions']
    }
    owners = _checked_mouths(model, patches)
    center = query['center']['region_id']
    states = {}
    for name, (arm, piece) in pieces.items():
        owner = query[name]['region_id']
        states[name] = (
            _classify(owner, center, owners[arm]) if owner is not None else None
        )
    incoming = {}
    if index:
        interval = tree['intervals'][index - 1]
        for kind, field, mapping in (
            ('regions', 'region_id', regions),
            ('openings', 'boundary_patch_id', openings),
        ):
            for link in interval[kind]['links']:
                key = f'from:{kind}:{link["larger_id"]}'
                incoming[key] = dict(
                    checked=query[key][field], native=mapping[link['smaller_id']]
                )
    agrees = (
        len(regions) == len(reference)
        and set(regions.values()) == set(reference)
        and len(openings) == len(patches)
        and set(openings.values()) == {p['patch_id'] for p in patches}
        and all(
            sorted(openings[i] for i in r['opening_ids']) == reference[regions[r['id']]]
            for r in level['regions']
        )
        and all(
            query[f'at:openings:{o["id"]}']['region_id'] == regions[o['component_id']]
            for o in level['openings']
        )
        and center is not None
        and center == regions[row['center_component']]
        and all(
            query[name]['region_id'] == regions[p['hull_component']]
            and states[name] == p['state']
            for name, (_, p) in pieces.items()
        )
        and all(
            {regions[i] for i in row['mouth_components'][arm]} == ids
            for arm, ids in owners.items()
        )
        and all(link['checked'] == link['native'] for link in incoming.values())
    )
    return dict(
        probe_nm=str(model.probe),
        model_sha256=model.digest,
        topology_sha256=receipt['certificate_sha256'],
        region_map=regions,
        opening_map=openings,
        incidence=reference,
        incoming=incoming,
        selected_faces_open={a: bool(ids) for a, ids in owners.items()},
        witness_states=states,
        native_agrees=agrees,
    )


def evaluate(path: Path, *, additional: bool = False) -> dict:
    """Check the registered receiving levels or the separate large-probe follow-up."""
    raw = path.read_bytes()
    pair = json.loads(gzip.decompress(raw))
    if (
        pair['protocol_sha256'] != PROTOCOL
        or pair['input_sha256'] != INPUT
        or pair['original']['history_sha256'] != ORIGINAL
    ):
        raise ValueError('The reference needs the registered terminal comparison')
    result: dict = dict(
        schema='topomt.benchlab.terminal-reference/1',
        trees_sha256=sha256(raw).hexdigest(),
    )
    for variant, base in [
        ('original', reserve(tighter_north=True)),
        ('edited', edited_model()),
    ]:
        study = pair[variant]
        history = (
            _read(CASE / 'span_history_v1.json.gz', ORIGINAL)
            if variant == 'original'
            else study['history']
        )
        if history['source_sha256'] != base.digest or history['radii_nm'] != list(
            RADII
        ):
            raise ValueError('Reference input and archived sweep differ')
        tree = study['tree']
        if _annotate(history, tree) != study['levels']:
            raise ValueError('The annotated tree differs from its source')
        rows = {}
        for r in RADII[-1:] if additional else CHECKS[variant]:
            print(variant, r, flush=True)
            record = _check_cut(
                replace(base, probe=Fraction(r)),
                history['cuts'][r],
                tree,
                RADII[::-1].index(r),
            )
            if not record['native_agrees']:
                raise ArithmeticError(
                    f'Independent check disagrees at {variant} {r} nm: {record}'
                )
            rows[r] = record
        if additional:
            result.setdefault('additional', {})[variant] = rows[RADII[-1]]
        else:
            result[variant] = rows
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--reference', type=Path)
    args = parser.parse_args()
    if args.reference:
        result = evaluate(args.reference)
        result.update(evaluate(args.reference, additional=True))
    else:
        result = observe()
    _write(args.output, result)
