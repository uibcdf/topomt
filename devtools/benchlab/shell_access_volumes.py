"""Reproduce the BenchLab volume and continuous enclosure study on the opened shell."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from typing import Any, Literal

from devtools.benchlab.probe_access_volumes import access_gain, measure_cut, native_data
from devtools.benchlab.probe_radius_tree import probe_radius_tree
from devtools.reference_validator.model import (
    Box,
    HullDomain,
    Model,
    decode_scalar,
    point,
    record_digest,
)
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify._interval import _Interval
from devtools.reference_validator.verify.boundary_volume import children
from devtools.reference_validator.verify.geometry import (
    _squared,
    segment_is_free,
    volume,
)
from devtools.reference_validator.volume_request import VolumeRequest
from devtools.verify_closed_shell_wall_cover import _check_partition
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

ROOT = Path(__file__).resolve().parents[2]
ARTIFACTS = ROOT / 'docs/content/benchlab/synthetic/shell_with_opening/artifacts'
STUDY = ARTIFACTS / 'access_volumes_v1'


def _profile(profile, spec):
    directory = ROOT / spec['model_directory'] / profile
    capsule = (
        ARTIFACTS.parents[1]
        / 'artifacts/reference_validator_edge_v1/bundle_manifest.json'
    )
    members = json.loads(capsule.read_bytes())['members']
    records = []
    for kind, filename in [
        ('models', 'model.json'),
        ('verification', 'verification.json'),
    ]:
        raw = (directory / filename).read_bytes()
        if (
            sha256(raw).hexdigest()
            != members[f'{kind}/shell_with_opening/{profile}.json']
        ):
            raise ValueError(
                'Shell model or volume receipt differs from the archived validator'
            )
        records.append(json.loads(raw))
    return records


def read_model_and_cover() -> tuple[Model, dict, dict]:
    """Read the 3 Å model and its volume receipt along with the independent shell cover."""
    protocol = json.loads((STUDY / 'protocol.json').read_bytes())
    record, receipt = _profile('profile_1', protocol)
    model = Model.from_record(record)
    if model.source_sha256 != protocol['source_sha256']:
        raise ValueError('The shell model differs from the declared source')
    return (
        model,
        json.loads((ARTIFACTS / 'access_bracket_v2/certificate.json').read_bytes()),
        receipt,
    )


def _reference_volume(model, receipt):
    if (
        receipt['model_sha256'] != model.digest
        or receipt['verification_status'] != 'accepted'
        or receipt['kind'] != 'power_edge_volume'
        or receipt['volume_unit'] != 'nm**3'
        or receipt['precision_status'] != 'resolved'
        or not receipt['topology_complete']
    ):
        raise ValueError('Missing checked volume on the specified model')
    return _Interval(
        decode_scalar(receipt['volume_lower']), decode_scalar(receipt['volume_upper'])
    )


def sealed_interval(
    model: Model,
    cover: dict,
    start_nm: Fraction,
    stop_nm: Fraction,
    volume_receipt: dict,
) -> dict[str, Any]:
    """Prove a lower bound on enclosed volume for every radius in a closed interval.

    Replay each dyadic subdivision against the exact source facet and atom.
    Use the fit lower bound at a probe at least as large as the interval's
    upper endpoint. No interpolation between sampled cuts enters the proof.
    """
    if not 0 <= start_nm <= stop_nm <= model.probe:
        raise ValueError('The fit witness radius must bound the entire interval')
    _, archived = _profile(
        'profile_1', json.loads((STUDY / 'protocol.json').read_bytes())
    )
    if volume_receipt != archived:
        raise ValueError('The volume witness differs from the checked shell receipt')
    fit = _reference_volume(model, volume_receipt)
    if (
        not isinstance(model.domain, HullDomain)
        or cover['input_sha256'] != model.source_sha256
    ):
        raise ValueError('The hull cover must refer to this exact source model')
    faces = cover['hull_faces']
    verified_faces = {
        tuple(sorted(f['source_ids']))
        for f in model.domain.to_record()['certificate']['facets']
    }
    # The frozen shell has triangular facets. Cover indices refer to local
    # source rows. The exact validator hull establishes coverage of the boundary.
    atoms = model.atoms
    if (
        any(
            len(f) != 3 or any(type(i) is not int or not 0 <= i < len(atoms) for i in f)
            for f in faces
        )
        or len(faces) != len(verified_faces)
        or {tuple(sorted(atoms[i].source_id for i in f)) for f in faces}
        != verified_faces
    ):
        raise ValueError('The cover triangles must match every exact hull facet once')
    paths: list[list[list[int]]] = [[] for _ in faces]
    margins = []
    for leaf in cover['cover_leaves']:
        i, j, path = (
            leaf[k]
            for k in ('hull_face_index', 'covering_atom_index', 'subdivision_path')
        )
        if (
            type(i) is not int
            or not 0 <= i < len(faces)
            or type(j) is not int
            or not 0 <= j < len(atoms)
            or any(type(k) is not int or not 0 <= k < 4 for k in path)
        ):
            raise ValueError('Invalid hull cover witness')
        triangle = tuple(atoms[k].center for k in faces[i])
        for child in path:
            triangle = children(triangle)[child]
        margin = (atoms[j].radius + start_nm) ** 2 - max(
            _squared(p, atoms[j].center) for p in triangle
        )
        if margin <= 0:
            raise ValueError(
                'A cover leaf lacks strict containment at the requested radius'
            )
        paths[i].append(path)
        margins.append(margin)
    for partition in paths:
        _check_partition(partition)
    return dict(
        start_nm=str(start_nm),
        stop_nm=str(stop_nm),
        fit_witness_nm=str(model.probe),
        facets=len(faces),
        leaves=len(margins),
        minimum_squared_margin_nm2=str(min(margins)),
        enclosed_lower_nm3=str(fit.lower),
        volume_model_sha256=model.digest,
        volume_certificate_sha256=volume_receipt['certificate_sha256'],
        cover_sha256=record_digest(cover),
    )


def _bounds(value):
    return [str(value.lower), str(value.upper)]


def _overlap(a, b):
    return max(a.lower, b.lower) <= min(a.upper, b.upper)


def _sections(model, spec):
    bounds = bounding_box(model)
    axis = 'xyz'.index(spec['section_axis'])
    pivot = Fraction(spec['section_boundary_nm'])
    lo, hi = list(bounds.lower), list(bounds.upper)
    lo[axis] = hi[axis] = pivot
    return dict(
        whole=None,
        opposite_cap=Box(bounds.lower, point(hi)),
        toward_cap=Box(point(lo), bounds.upper),
    )


def _measure_sections(current, model, sections, request, backend):
    cuts = {
        name: measure_cut(current, model, section=section, backend=backend)
        for name, section in sections.items()
    }
    whole, lower, upper = (cuts[k] for k in ('whole', 'opposite_cap', 'toward_cap'))
    if whole.geometric_nm3 != lower.geometric_nm3 + upper.geometric_nm3 or any(
        not _overlap(whole.by_region[i], lower.by_region[i] + upper.by_region[i])
        for i in whole.by_region
    ):
        raise ValueError('Volumes of the fixed sections disagree with the whole hull')
    measurements = {}
    for name, cut in cuts.items():
        if not all(
            request.satisfied(b.lower, b.upper)
            for b in (*cut.by_region.values(), cut.fit, cut.ocean, cut.enclosed)
        ):
            raise ValueError('Volume cannot be assigned at the requested precision')
        measurements[name] = dict(
            geometric_nm3=str(cut.geometric_nm3),
            fit=_bounds(cut.fit),
            any_mouth=_bounds(cut.ocean),
            enclosed=_bounds(cut.enclosed),
            branches={str(i): _bounds(v) for i, v in cut.by_region.items()},
        )
    return cuts, measurements


@attributed('dfnd')
def run(*, backend: Literal['python', 'rust'] = 'python') -> dict[str, Any]:
    """Calculate three native cuts on the whole shell and on each side of its equator."""
    protocol_bytes = (STUDY / 'protocol.json').read_bytes()
    spec = json.loads(protocol_bytes)
    base_model, cover, sealed_receipt = read_model_and_cover()
    proofs = []
    models = []
    for profile in spec['profiles_largest_first']:
        record, receipt = _profile(profile, spec)
        model = replace(base_model, probe=decode_scalar(record['probe']))
        if model.digest != record_digest(record):
            raise ValueError('The radius series requires one fixed atom model and hull')
        models.append(model)
        proofs.append(receipt)
    references = [_reference_volume(m, p) for m, p in zip(models, proofs, strict=True)]
    data = native_data(models[0], backend=backend)
    radii = [float(m.probe) for m in models]
    tree = probe_radius_tree(
        data,
        puw.quantity(radii, 'nm'),
        backend=backend,
        anchors={'origin': puw.quantity(spec['anchor_nm'], 'nm')},
    )
    sections = _sections(base_model, spec)
    cuts: dict[str, list] = {name: [] for name in sections}
    levels = []
    tolerance = Fraction(1, 2 ** spec['requested_width_exponent'])
    request = VolumeRequest(volume(base_model.domain) * tolerance, tolerance)
    for model, ref, proof, level in zip(
        models, references, proofs, tree['levels'], strict=True
    ):
        current = (
            data
            if model is models[0]
            else data.at_probe(puw.quantity(float(model.probe), 'nm'), backend=backend)
        )
        if (len(level['regions']), len(level['openings'])) != (
            proof['n_components'],
            proof['n_boundary_patches'],
        ):
            raise ValueError('DFND and reference partition differ on the shell')
        regional, measurements = _measure_sections(
            current, model, sections, request, backend
        )
        for name, cut in regional.items():
            cuts[name].append(cut)
        if regional['whole'].result_key != level['result_key'] or not _overlap(
            regional['whole'].fit, ref
        ):
            raise ValueError('The cut or the whole-hull reference differs')
        levels.append(
            dict(
                probe_nm=str(model.probe),
                model_sha256=model.digest,
                result_key=level['result_key'],
                origin_access=level['anchors']['origin']['access'],
                origin_region=level['anchors']['origin']['component_id'],
                openings={str(r['id']): r['opening_ids'] for r in level['regions']},
                reference_nm3=_bounds(ref),
                reference_certificate_sha256=proof['certificate_sha256'],
                sections=measurements,
            )
        )
    gains = {}
    for name, series in cuts.items():
        targets = {}
        for target in ('any_mouth', 'origin'):
            result = access_gain(
                tree,
                series[1],
                series[2],
                anchor=None if target == 'any_mouth' else 'origin',
            )
            if result['status'] != 'resolved':
                raise ValueError('Missing shell branch containment')
            for k in ('newly_habitable', 'newly_connected'):
                interval = result[k]
                if not request.satisfied(interval.lower, interval.upper):
                    raise ValueError('Gain exceeds the requested volume width')
                result[k] = _bounds(interval)
            targets[target] = result
        gains[name] = targets
    whole_gain = gains['whole']['any_mouth']
    for key, expected in [
        ('newly_habitable', references[2] - references[1]),
        ('newly_connected', references[1]),
    ]:
        if not _overlap(_Interval(*map(Fraction, whole_gain[key])), expected):
            raise ValueError('Shell access gain differs from its reference interval')
    start_nm, stop_nm = map(Fraction, spec['continuous_sealed_range_nm'])
    sealed = sealed_interval(base_model, cover, start_nm, stop_nm, sealed_receipt)
    if Fraction(sealed['enclosed_lower_nm3']) * 1000 <= Fraction(
        spec['minimum_enclosed_angstrom3']
    ):
        raise ValueError(
            'The continuous lower bound falls short of the reference target'
        )
    return dict(
        schema='topomt.benchlab.shell-access-volumes/1',
        protocol_sha256=sha256(protocol_bytes).hexdigest(),
        backend=backend,
        source_sha256=base_model.source_sha256,
        volume_unit='nm**3',
        levels=levels,
        branch_inclusions=[v['regions']['links'] for v in tree['intervals']],
        gains_3_to_1_4_angstrom=gains,
        continuous=sealed,
    )


def shell_path(model: Model, cover: dict) -> dict:
    """Check a rational origin-to-cap segment against every expanded ball."""
    path = cover['origin_path']
    face = [model.atoms[i] for i in cover['hull_faces'][path['face_index']]]
    source_ids = sorted(a.source_id for a in face)
    if (
        cover['input_sha256'] != model.source_sha256
        or not isinstance(model.domain, HullDomain)
        or source_ids
        not in [
            sorted(f['source_ids'])
            for f in model.domain.to_record()['certificate']['facets']
        ]
    ):
        raise ValueError('The path must end on an exact triangular hull facet')
    weights = [Fraction(w) for w in path['barycentric_weights']]
    if len(weights) != len(face) or min(weights) <= 0:
        raise ValueError('Invalid path barycentric weights')
    # Normalize the received binary64 weights exactly so the endpoint really
    # belongs to the triangle of the validator model.
    end = point(
        [
            sum(w * a.center[k] for w, a in zip(weights, face, strict=True))
            / sum(weights)
            for k in range(3)
        ]
    )
    if not segment_is_free(model, point((0, 0, 0)), end):
        raise ValueError('The origin-to-cap path lacks strict all-atom clearance')
    return dict(
        probe_nm=str(model.probe),
        model_sha256=model.digest,
        face_source_ids=source_ids,
        origin_nm=['0', '0', '0'],
        hull_point_nm=[str(x) for x in end],
    )


@attributed('dfnd')
def volume_curve(*, backend: Literal['python', 'rust'] = 'python') -> dict:
    """Add the predeclared shell radii to the checked branch-volume measurements."""
    raw = (STUDY / 'curve_protocol.json').read_bytes()
    spec = json.loads(raw)
    parent = (STUDY / spec['parent_protocol']).read_bytes()
    source = (STUDY / spec['base_samples']).read_bytes()
    earlier = json.loads(source)
    model, cover, volume_receipt = read_model_and_cover()
    if (
        earlier['protocol_sha256'] != sha256(parent).hexdigest()
        or earlier['source_sha256'] != model.source_sha256
    ):
        raise ValueError('The curve requires the matching parent measurement')
    sections = _sections(model, json.loads(parent))
    tolerance = Fraction(1, 2 ** json.loads(parent)['requested_width_exponent'])
    request = VolumeRequest(volume(model.domain) * tolerance, tolerance)
    base = native_data(model, backend=backend)
    levels = [
        {k: row[k] for k in ('probe_nm', 'model_sha256', 'result_key', 'sections')}
        for row in earlier['levels']
    ]
    for r in spec['additional_radii_angstrom']:
        nm = float(Fraction(r) / 10)
        current = base.at_probe(puw.quantity(nm, 'nm'), backend=backend)
        sample = replace(model, probe=Fraction(nm))
        _, values = _measure_sections(current, sample, sections, request, backend)
        levels.append(
            dict(
                probe_nm=str(sample.probe),
                model_sha256=sample.digest,
                result_key=current.dfn.parameters['result_key'],
                sections=values,
            )
        )
    levels.sort(key=lambda level: Fraction(level['probe_nm']))
    for small, large in zip(levels, levels[1:]):
        if Fraction(small['probe_nm']) >= Fraction(large['probe_nm']):
            raise ValueError('Volume curve requires distinct increasing radii')
        for section in sections:
            for name in ('fit', 'any_mouth'):
                if Fraction(small['sections'][section][name][0]) < Fraction(
                    large['sections'][section][name][1]
                ):
                    raise ValueError(
                        'The volume intervals do not establish the expected nesting'
                    )
    open_nm, sealed_nm = (
        Fraction(float(Fraction(spec[k]) / 10))
        for k in ('open_control_angstrom', 'sealed_control_angstrom')
    )
    path = shell_path(replace(model, probe=open_nm), cover)
    seal = sealed_interval(model, cover, sealed_nm, sealed_nm, volume_receipt)
    by_probe = {Fraction(row['probe_nm']): row['sections']['whole'] for row in levels}
    if (
        Fraction(by_probe[open_nm]['any_mouth'][0]) <= 0
        or Fraction(by_probe[sealed_nm]['any_mouth'][1]) != 0
        or Fraction(by_probe[sealed_nm]['enclosed'][0])
        < Fraction(seal['enclosed_lower_nm3'])
    ):
        raise ValueError(
            'Curve disagrees with the independently checked path or hull cover'
        )
    return dict(
        schema='topomt.benchlab.shell-volume-curve/1',
        protocol_sha256=sha256(raw).hexdigest(),
        base_measurements_sha256=sha256(source).hexdigest(),
        source_sha256=model.source_sha256,
        backend=backend,
        volume_unit='nm**3',
        open_path=path,
        sealed=seal,
        levels=levels,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    parser.add_argument('--curve', action='store_true')
    args = parser.parse_args()
    calculate = volume_curve if args.curve else run
    print(json.dumps(calculate(backend=args.backend), indent=2))
