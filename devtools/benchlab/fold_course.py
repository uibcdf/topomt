"""Enclose every transverse width along a short continuation of each crease."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.catalog_topology import PDBS, read_reference
from devtools.benchlab.folded_course_transfer import FRAMES
from devtools.benchlab.local_wet_shape import ZERO, wall_band
from devtools.benchlab.wall_rays import along
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify._interval import _sqrt
from topomt.dfnd.core.probe_regions import dot, sub


def _possible(model, a, b, ray, upper):
    # The sweep from the origin line to the common wall bound is a
    # rectangle. Orthogonal projection with clamping gives its exact
    # distance to a site, including the four corners.
    axis = sub(b, a)
    size = _sqrt(dot(ray, ray), 96)
    limit = upper / size.lower
    sites = {}
    for atom in model.atoms:
        v = sub(atom.center, a)
        t = dot(v, axis) / dot(axis, axis)
        s = dot(v, ray) / dot(ray, ray)
        closest = along(along(a, axis, max(0, min(1, t))), ray, max(0, min(limit, s)))
        residual = sub(atom.center, closest)
        if dot(residual, residual) <= (atom.radius + model.probe) ** 2:
            sites[atom.source_id] = t
    if not sites:
        raise ArithmeticError('Certified wall has no candidate site')
    return sites


def band(model: Model, a: tuple, b: tuple, side: tuple) -> dict | None:
    """Certify widths and ask if both limiting distances vary the same way."""
    if a == b:
        raise ValueError('Expected distinct stations')
    ranges = []
    candidates = []
    trends = []
    for ray in (point([-v for v in side]), side):
        bounds = wall_band(model, a, b, ZERO, ray)
        if bounds is None or bounds[0] <= 0:
            return None
        sites = _possible(model, a, b, ray, bounds[1])
        ranges.append(bounds)
        candidates.append(sorted(sites))
        # The projection along each ray is constant. A site beyond the
        # far station approaches the ray strictly throughout the band.
        if len(sites) == 1:
            t = next(iter(sites.values()))
            if t >= 1:
                trends.append('decreasing')
            elif t <= 0:
                trends.append('increasing')
    widths = [str(sum(pair)) for pair in zip(*ranges, strict=True)]
    return dict(
        width_nm=widths,
        candidates=candidates,
        trend=trends[0]
        if len(trends) == 2 and len(set(trends)) == 1
        else 'undetermined',
    )


def study() -> dict:
    """Advance in quarters of the independently checked inset, up to twice it."""
    frames = FRAMES.read_bytes()
    source = FRAMES.with_name('fold_sections_v1.json').read_bytes()
    sections = json.loads(source)
    base = read_reference('edge_cavity')
    model = catalog_hull_model(PDBS['edge_cavity'], base, base['profiles'][0])
    if (
        model.digest != sections['model_sha256']
        or sha256(frames).hexdigest() != sections['source_sha256']
    ):
        raise ValueError('Unexpected crease source')
    atoms = {a.source_id: a.center for a in model.atoms}
    folds = []
    for entry, row in zip(
        json.loads(gzip.decompress(frames))['profiles'][0]['folds'],
        sections['sections'],
        strict=True,
    ):
        if (
            entry['edge_atoms'] != row['edge_atoms']
            or row['public_status'] != 'measured'
        ):
            raise ValueError('Expected the measured carrier')
        a, b = (atoms[i] for i in row['edge_atoms'])
        start = point(list(map(F, entry['witness_nm'])))
        shift = sub(point(list(map(F, row['station_nm']))), start)
        bands = []
        for i in range(8):
            left, right = [along(start, shift, F(j, 4)) for j in (i, i + 1)]
            report = band(model, left, right, point(sub(b, a)))
            if report is None:
                break
            bands.append(report)
        folds.append(
            dict(
                edge_atoms=row['edge_atoms'],
                bands=bands,
                first_unresolved_quarter=len(bands) + 1 if len(bands) < 8 else None,
            )
        )
    return dict(
        schema='topomt.benchlab.fold-course/1',
        folds=folds,
        sections_sha256=sha256(source).hexdigest(),
    )


if __name__ == '__main__':
    print(json.dumps(study(), sort_keys=True, indent=2))
