"""Read support, patches and limiting contacts on a wet parent or chamber."""

from collections import defaultdict
from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from .core.probe_regions import along
from .core.region_contacts import _crossing
from .wall_areas import _areas, _measure

_KINDS = ('isolated', 'curve', 'patch')


def _witness(atlas, source, radii, i, hit):
    """Keep exact nm construction data alongside the two display positions."""
    dim, site, v, a, b = hit
    x = _crossing(atlas, i, a, b)
    factor = F(radii[i]) * atlas.scale / atlas.radii[i]
    q = along(atlas.xyz[i], x, factor)

    def position(point):
        return puw.quantity([float(F(c, atlas.scale)) for c in point], 'nm')

    return dict(
        kind=_KINDS[dim],
        dimension=dim,
        approach_atom_index=source[site],
        approach_nm=atlas.witnesses_nm(v),
        limit_nm=atlas.witnesses_nm(a) if b is None else None,
        chord_nm=None if b is None else (atlas.witnesses_nm(a), atlas.witnesses_nm(b)),
        limiting_center=position(x),
        contact_point=position(q),
    )


@attributed('component_analysis')
def _feature_atom_contacts(topo, feature):
    view, atlas, contacts = _measure(
        getattr(topo, 'dfnd', None), feature, include_contacts=True, topo=topo
    )
    network = topo.dfnd.network
    source = list(map(int, network.atom_indices_map))
    support: dict[int, list[int]] = defaultdict(list)
    touched: dict[int, dict[int, int]] = defaultdict(dict)
    for rid, region in view['regions'].items():
        for idx in region['atom_indices']:
            support[idx].append(rid)
        for i, hit in contacts[rid].items():
            idx = source[i]
            touched[idx][rid] = hit[0]
            if idx not in region['atoms']:
                region['atoms'][idx] = _areas([])
            region['atoms'][idx].update(
                _witness(atlas, source, network.atom_radii, i, hit)
            )
    if 'part_of' not in view and (
        feature.atom_indices is None or sorted(support) != sorted(feature.atom_indices)
    ):
        raise ValueError('Feature atom support disagrees with its wet carriers')

    atoms = {}
    for idx in sorted(source):
        hits = touched.get(idx, {})
        dim = max(hits.values(), default=None)
        areas = view['atoms'][idx] if idx in view['atoms'] else _areas([])
        # A patch in one region can coexist with a point in another.
        atoms[idx] = {
            **areas,
            'kind': 'excluded' if dim is None else _KINDS[dim],
            'dimension': dim,
            'support_region_ids': sorted(support.get(idx, [])),
            'region_ids': sorted(hits),
        }
    return {
        **view,
        'method': 'power_cell_limiting_contacts',
        'support_atom_indices': sorted(support),
        'wall_atom_indices': sorted(view['atoms']),
        'contactable_atom_indices': sorted(touched),
        'atoms': atoms,
    }
