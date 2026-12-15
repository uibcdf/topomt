"""Compare the free volume, open hull and curved walls of three controls."""

import argparse
import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from math import inf, nextafter
from pathlib import Path
from typing import Literal

import topomt as tpm
from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab import single_opening as prior
from devtools.benchlab.exposed_walls import integrate
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_exit_reference import (
    GROOVE,
    PROTOCOL_SHA,
    STUDIES,
    TUBE,
    model_for,
    tube_path,
)
from devtools.benchlab.local_exit_study import _opening_at, _receive
from devtools.benchlab.local_moments import _store
from devtools.benchlab.opening_bands import opening_areas
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.shape_study import observation
from devtools.reference_validator.model import Model
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._anchor import locate_anchor

WELL = prior.WELL
CUTS = [
    (case, r)
    for case in (WELL, GROOVE, TUBE)
    for r in (1.4, 1.2 if case == TUBE else 2.2)
]
PROTOCOL = sha256((STUDIES / GROOVE / 'shape_protocol.md').read_bytes()).hexdigest()


def archive(case: str, radius: float) -> Path:
    """Return the registered observation path for one probe in angstroms."""
    if (case, radius) not in CUTS:
        raise ValueError('Unregistered geometry or probe')
    return STUDIES / GROOVE / f'opening_{case}_{round(10 * radius)}_v1.json.gz'


def _witnesses(case, radius, topo, model, backend):
    def locate(position):
        return locate_anchor(
            topo.dfnd, puw.quantity(list(position), 'nm'), backend=backend
        )

    if case == TUBE:
        route = tube_path(model)
        ends = [locate(route[0]), locate(route[-1])]
        if (
            len({_opening_at(v) for v in ends}) != 2
            or ends[0]['component_id'] != ends[1]['component_id']
        ):
            raise ValueError('Missing a terminal opening on the verified path')
        return
    raw = prior.ARCHIVE.read_bytes()
    if (
        sha256(raw).hexdigest()
        != '5a64204f55bc800e0ae0a2e65760550b7de305209c1f0f096f9af2f5e8bc8a7f'
    ):
        raise ValueError('Different fixed-point survey')
    cut = json.loads(gzip.decompress(raw))[case]['profiles'][int(radius == 2.2)]
    if cut['model_sha256'] != model.digest:
        raise ValueError('Changed steric model')
    owners = {p['feature_id']: p['component_id'] for p in cut['parents']}
    for saved in cut['stations'].values():
        if saved['hull'] == 'interior':
            current = locate(tuple(map(F, saved['nm'])))
            if (current['access'], current['component_id']) != (
                saved['access'],
                owners.get(saved['feature_id']),
            ):
                raise ValueError('Fixed interior position has changed ownership')


def receive(
    case: str, radius: float, backend: Literal['python', 'rust']
) -> tuple[Model, tpm.Topography, dict]:
    """Verify the molecular query, reference positions and each public parent."""
    archive(case, radius)
    if (
        PROTOCOL_SHA
        != '12fee5308b7cfeb9f5602309b2a648830060863f16b4d816168c5e7c1a8cf97c'
    ):
        raise ValueError('Changed reference selection')
    if case == TUBE:
        reference = model_for(case, radius)
        tube_path(reference)
    else:
        reference = prior._reference(case)[0][int(radius == 2.2)]
    topo, _, model = _receive(case, radius, backend, reference)
    if case == TUBE:
        if any(
            float(a.radius) != nextafter(float(b.radius), inf)
            for a, b in zip(model.atoms, reference.atoms, strict=True)
        ):
            raise ValueError('Changed reader radius')
        catalog._check_public(topo, topo.dfnd.dfn.region_graph)
    else:
        receipt = catalog.read_reference(case)
        catalog.inspect(topo, receipt, receipt['profiles'][int(radius == 2.2)])
    _witnesses(case, radius, topo, model, backend)
    features = {}
    for f in topo.values():
        if f.feature_type == 'mouth':
            continue
        row = topo.get_feature_depth_profile(f.feature_id)
        features[f.feature_id] = dict(
            feature_type=f.feature_type,
            component=row['component_id'],
            max_hops=row['max_depth_hops'],
            mouths={
                p['mouth_id']: dict(id=i, patch_ids=p['patch_ids'])
                for i, p in row['openings'].items()
            },
        )
    return (
        model,
        topo,
        dict(
            case=case,
            probe_A=radius,
            probe_nm=str(model.probe),
            model=model.digest,
            reference=reference.digest,
            features=features,
            axes='zx' if case == TUBE else 'xy',
        ),
    )


def _save(data):
    if isinstance(data, dict):
        return {str(i): _save(x) for i, x in data.items()}
    return [str(data.lower), str(data.upper)]


@attributed('dfnd', route='benchlab')
def measure(case: str, radius: float) -> dict:
    """Measure a registered probe using one strict Python query.

    Parameters
    ----------
    case, radius
        Frozen case name and probe radius in angstroms.

    Returns
    -------
    dict
        Source-bound volumes, areas, band profiles and shapes in nm units.

    Raises
    ------
    ValueError, ArithmeticError
        Support, identity, area closure or precision checks failed.
    """
    model, topo, source = receive(case, radius, 'python')
    data = getattr(topo, 'dfnd')
    apertures = opening_areas(model, data.dfn.region_graph, source['axes'])
    regions = integrate(model, data)
    parents = {}
    for key, feature in source['features'].items():
        cid = feature['component']
        row = regions.pop(cid)
        mouths = {mid: apertures.pop(p['id']) for mid, p in feature['mouths'].items()}
        if not agree(_sum(m['total'] for m in mouths.values()), row['hull']):
            raise ArithmeticError('Physical and graph openings disagree')
        parents[key] = dict(
            moments=_store(row['raw']),
            wall=_save(row['wall']),
            atoms=_save(row['walls']),
            hull=_save(row['hull']),
            mouths=_save(mouths),
            open_share=_save(row['hull'] / (row['wall'] + row['hull'])),
            **observation(model, data, row['raw'], component=cid),
        )
    if regions or apertures:
        raise ValueError('Missing public parent or mouth')
    return dict(protocol=PROTOCOL, source=source, parents=parents)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case')
    parser.add_argument('radius', type=float)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, measure(args.case, args.radius))
