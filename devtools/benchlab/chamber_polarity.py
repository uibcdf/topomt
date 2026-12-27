"""Test two group scales on synthetic ring labels, without typing a molecule."""

from copy import deepcopy
from fractions import Fraction as F

import molsysmt as msm
from molsysmt.native import MolSys

from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.chamber_atom_roles import _tube_model
from topomt._ackredit import attributed

_WEIGHTS = ('count', 'wall', 'contact')


def _profiles(case):
    model, _ = _tube_model(case)
    topo = _capture(model)
    (channel,) = [k for k in topo if topo[k].feature_type == 'channel']
    ids = topo.register_axial_chambers(channel, backend='python')
    return tuple(topo.get_feature_wall_profile(i) for i in ids)


def _mean(row, scores, weight):
    """Bound the mean on known support for the nonnegative table entries."""
    if row['known']['count'] == 0:
        return None
    lo = hi = F(0)
    for label, part in row['labels'].items():
        fraction = part['fraction_of_known'][weight]
        if fraction['value'] is None:
            return None
        score = scores[label]
        a, b = map(F, fraction['interval'])
        lo += score * a
        hi += score * b
    return lo, hi


def _lookup(source, known, scale):
    values = msm.physchem.get_polarity(
        source,
        element='group',
        selection=known,
        definition=scale,
    )
    # Read the decimal scale as tabulated. Only the spatial weighting
    # has numerical integration uncertainty in this experiment.
    scores = {str(i): F(str(v)) for i, v in zip(known, values, strict=True)}
    if any(v < 0 for v in scores.values()):
        raise ValueError('This control assumes a nonnegative scale')
    return dict(group_scores=scores)


def _group_scores(source, names, scale):
    if scale not in ('grantham', 'zimmerman'):
        raise ValueError('Choose a supported group polarity scale')
    known = [
        i for i, name in names.items() if name and name.upper() not in ('DUM', 'X')
    ]
    if not known:
        return dict(group_scores={}, scientific_attribution=None)
    lookup = attributed(f'{scale}_polarity', route='benchlab')(_lookup)
    return lookup(source, known, scale)


def _observe(profiles, names, scale):
    # Each synthetic group names one ring. The four buried atoms have
    # no assignment. Only original source indices link labels to walls.
    names = tuple(name.upper() for name in names)
    source = MolSys(n_atoms=12, n_groups=3)
    source.topology.atoms['group_index'] = [i // 4 for i in range(12)]
    source.topology.groups['group_name'] = list(names)
    assignment = _group_scores(source, dict(enumerate(names)), scale)
    scores = assignment['group_scores']
    groups = msm.get(source, element='atom', group_index=True)
    labels = {i: str(g) if str(g) in scores else None for i, g in enumerate(groups)}
    rows = []
    for profile in profiles:
        row = profile.composition(
            labels,
            label_source=f'Synthetic rings {names}, MolSysMT {scale}',
            source_id=profile.source_id,
        )
        rows.append(
            dict(
                composition=row,
                scale=scale,
                ring_names=names,
                group_scores=scores.copy(),
                scale_attribution=deepcopy(assignment['scientific_attribution']),
                mean={w: _mean(row, scores, w) for w in _WEIGHTS},
            )
        )
    return rows


if __name__ == '__main__':
    print('MolSysMT', msm.__version__)
    print(
        'case, ring names, scale, chamber, known means (count, wall, contact), wall coverage'
    )
    for case in ('original', 'offset', 'buried'):
        profiles = _profiles(case)
        for names, scale in (
            (('ASP', 'ALA', 'ARG'), 'grantham'),
            (('ASP', 'ALA', 'ARG'), 'zimmerman'),
            (('HIS', 'ALA', 'ARG'), 'zimmerman'),
            (('GLY', 'DUM', 'ARG'), 'zimmerman'),
        ):
            for result in _observe(profiles, names, scale):
                summary = result['composition']
                means = [
                    'unknown' if pair is None else f'{float(sum(pair) / 2):.6f}'
                    for pair in result['mean'].values()
                ]
                print(
                    case,
                    '/'.join(names),
                    scale,
                    summary['feature_id'],
                    *means,
                    summary['coverage']['wall']['value'],
                )
