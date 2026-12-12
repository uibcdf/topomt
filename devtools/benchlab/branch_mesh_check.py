"""Check all five meshes against the same independent probe spaces."""

import argparse
from fractions import Fraction
from pathlib import Path

from devtools.benchlab import branch_attachment as branch
from devtools.benchlab import branch_mesh as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.mouth_competition import check_incidence
from devtools.benchlab.multiarm_chamber import CASE, _config
from devtools.benchlab.window_partition import _clip_points
from devtools.reference_validator.model import point

RESULTS = 'dc68511ad2c4d11d9d1d2a08ab6dd2389377b6409c714e07f1f04ab843450a8f'


def results() -> dict:
    """Read the frozen observations without rerunning DFND."""
    data = _read(CASE / 'branch_mesh_results_v1.json.gz', RESULTS)
    if (
        data['protocol_sha256'] != study.PROTOCOL
        or data['input_sha256'] != study.INPUT
        or set(data['cases']) != {'original', *study.spec()['single_insertions']}
    ):
        raise ValueError('Require every registered mesh')
    return data


def parent_check() -> dict:
    """Reuse independent clips at the unchanged physical selection radius."""
    ref = _read(
        CASE / 'branch_attachment_reference_v1.json.gz',
        study.spec()['branch_checks_sha256'],
    )
    row = ref['checks']['original_137']
    if (
        ref['predictions_sha256'] != study.prior.BRANCHES
        or row['hull']['model_sha256'] != study.models('original')[1].digest
    ):
        raise ValueError('Reference clips require the registered parent model')
    return row


def verify_launch(walk: dict, reference: dict) -> None:
    """Check complete component footprints and both fixed-box integrals in nm³."""
    for name, arm in walk['arms'].items():
        for role, anchor in [
            ('center', 'center'),
            ('first', name + '_1'),
            ('outer', name + '_2'),
        ]:
            members = {
                r['parent']
                for r in walk['regions'].values()
                if r['owner'] == walk['owners'][anchor]
            }
            if not members or members != set(arm['footprints'][role]):
                raise ArithmeticError('Wrong target or launch footprint')
        clip = reference['clips'][name]
        parts = [list(map(Fraction, p['volume_nm3'])) for p in arm['starts'].values()]
        bounds = [sum(side) for side in zip(*parts, strict=True)]
        if (
            clip['regions'] != 1
            or not clip['locations'][name + '_1']['free']
            or set(map(int, arm['starts'])) != set(arm['footprints']['first'])
            or not parts
            or any(lo <= 0 or lo > hi for lo, hi in parts)
            or not branch._matches(clip['volume_nm3'], arm['volume_nm3'])
            or not branch._matches(clip['volume_nm3'], bounds)
        ):
            raise ArithmeticError('Launch volume differs from the fixed box')


def _check_level(row, level, proof, context):
    source = row['witnesses'][level]
    nodes = source['nodes']
    positions = {
        f'node_{i}': point(list(map(Fraction, p))) for i, (_, p) in nodes.items()
    }
    patches = {
        f'patch_{i}': point(list(map(Fraction, p)))
        for i, p in source['patches'].items()
    }
    checked = _clip_points(context, {**positions, **patches})
    loc = {
        key: dict(
            free=v['point_state'] == 'free',
            region=v['region_id'],
            opening=v['boundary_patch_id'],
        )
        for key, v in checked.items()
    }
    owners = {f'node_{i}': v for i, (v, _) in nodes.items()}
    if level == 'selection':
        walk = row['walk']
        for i, r in walk['regions'].items():
            if nodes[i] != [r['owner'], r['witness_nm']]:
                raise ArithmeticError('Selection witness changed')
        if (
            walk['owners'].keys() != proof['locations'].keys()
            or nodes.keys() != walk['regions'].keys()
        ):
            raise ArithmeticError('Missing anchor or selection region')
        owners.update(walk['owners'])
        loc.update(proof['locations'])
    native = dict(
        region_owners=owners, hull_patches=list(patches), openings=source['openings']
    )
    check_incidence(native, dict(proof, locations=loc))
    return loc


def run() -> dict:
    """Verify both probe levels and score the registered rules after observation."""
    rows = results()['cases']
    original = parent_check()
    levels = {}
    for level, model in zip(
        ('open', 'selection'), study.models('original'), strict=True
    ):
        key = 'model_sha256' if level == 'selection' else 'open_model_sha256'
        index = int(level == 'selection')
        # Recheck containment for every mesh before sharing a physical proof.
        for name, row in rows.items():
            if row['walk'][key] != study.models(name)[index].digest:
                raise ValueError('Observed mesh does not match its contained site')
        proof, context = _measure_with_context(model, branch._anchors())
        if level == 'selection' and proof != original['hull']:
            raise ArithmeticError('Original independent selection changed')
        levels[level] = dict(
            proof=proof,
            locations={
                name: _check_level(row, level, proof, context)
                for name, row in rows.items()
            },
        )
    for row in rows.values():
        verify_launch(row['walk'], original)
    windows = _config()['window_locations_nm']
    scores: dict[str, dict] = {}
    for arm in branch.ARMS:
        target = 'inward' if branch.HIGH <= Fraction(windows[arm]) else 'outward'
        scores[arm] = dict(target=target)
        for method in ('analysis', 'walk'):
            votes = {
                name: (
                    row['analysis'] if method == 'analysis' else row['walk']['arms']
                )[arm]['preference']
                for name, row in rows.items()
            }
            scores[arm][method] = dict(
                votes=votes, passes=set(votes.values()) == {target}
            )
    return dict(
        schema='topomt.benchlab.branch-mesh-checks/1',
        results_sha256=RESULTS,
        parent_checks_sha256=study.spec()['branch_checks_sha256'],
        levels=levels,
        clips=original['clips'],
        scores=scores,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, run())
