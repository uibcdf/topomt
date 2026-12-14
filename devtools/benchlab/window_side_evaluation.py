"""Compare the frozen paired volumes with the chamber constructions."""

import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import window_sides as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_arm_reference import SHORT
from devtools.benchlab.chamber_longitudinal_profile import EVALUATION
from devtools.benchlab.chamber_minimum_refinement import CASE as SHIFTED
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.window_shape import _verify
from devtools.reference_validator.model import record_digest
from topomt._ackredit import attributed

PAIRS = 'df7aa2148d5f0d03607db235ab74e4526e6958b973021de7a09d655fad1ada86'
SHAPE = '5bca98daaddb0ab05a28f850e264d596ed45235d29f1796350b6c42d01de7498'
LAYERS = '1dceb5a365e59a2c07e545c7df91cbfaf8bec643e699ea3ac0ed3058fb2b5306'


def predictions(path: Path = study.CASE / 'window_sides_v1.json.gz') -> dict:
    """Require the original decisions, models and protocol before scoring."""
    data = _read(path, PAIRS)
    if (
        data['protocol_sha256'] != study.PROTOCOL
        or sha256((study.CASE / 'window_sides_protocol.md').read_bytes()).hexdigest()
        != study.PROTOCOL
        or data['scientific_sha256'] != record_digest(data['cases'])
        or {k: row['model_sha256'] for k, row in data['cases'].items()}
        != {k: m.digest for k, m, _ in study._models()}
    ):
        raise ValueError('The registered measurements or inputs changed')
    return data


def _targets(cases):
    old = _read(study.CASE / 'window_shape_v1.json.gz', SHAPE)['cases']
    targets = {}
    for name, row in old.items():
        if cases[name]['model_sha256'] != row['model_sha256']:
            raise ValueError('The shape comparison used a different model')
        for arm, baseline in row['arms'].items():
            positions = [abs(Fraction(p['station_nm'])) for p in baseline['sections']]
            for profile in cases[name]['arms'][arm].values():
                if [Fraction(p['distance_nm']) for p in profile['planes']] != positions:
                    raise ValueError('Different candidate sections')
            targets[name, arm] = baseline['construction_nm']
    earlier = _read(SHORT / 'evaluation_v1.json.gz', EVALUATION)['cases']
    shifted = _read(SHIFTED / 'reference_v1.json.gz', LAYERS)['held_out_hull']
    for name in ('shifted', 'taper', 'short'):
        ref = shifted if name == 'shifted' else earlier[name]['geometry']
        if (
            ref['hull']['model_sha256'] != cases[name]['model_sha256']
            or not ref['native_agrees']
        ):
            raise ValueError('Unmatched control geometry')
        targets[name, 'east'] = earlier[name]['expected_nm']
    targets['transfer', 'east'] = '1/2'
    return targets


def score(data: dict) -> dict:
    """Distinguish missing boxes, withheld decisions and changed station choices."""
    targets = _targets(data['cases'])
    results: dict[str, dict] = {}
    for name, case in data['cases'].items():
        results[name] = {}
        for arm, profiles in case['arms'].items():
            target = None if name == 'tube' else targets[name, arm]
            outcomes = []
            choices = []
            for length in map(str, study.LENGTHS):
                row = profiles[length]
                x = row['selected_nm']
                choices.append(x)
                if target is None and any(
                    not (Fraction(p['contrast'][0]) <= 0 <= Fraction(p['contrast'][1]))
                    for p in row['planes']
                ):
                    raise ArithmeticError('Nonzero contrast in the uniform tube')
                if row['status'] == 'missing':
                    outcomes.append('missing')
                elif x is None:
                    outcomes.append('abstain')
                else:
                    outcomes.append('match' if x == target else 'miss')
            results[name][arm] = dict(
                target_nm=target,
                choices_nm=choices,
                outcomes=outcomes,
                stable=None not in choices and len(set(choices)) == 1,
            )
    return results


@attributed('dfnd', route='benchlab')
def evaluate() -> dict:
    """Check the transfer hull and chamber box before interpreting its score."""
    data = predictions()
    reference = _verify(study.transfer(), 2 * study.H)
    return dict(
        schema='topomt.benchlab.window-sides-review/1',
        pairs_sha256=PAIRS,
        shape_sha256=SHAPE,
        arm_reference_sha256=EVALUATION,
        shifted_sha256=LAYERS,
        lengths_nm=list(map(str, study.LENGTHS)),
        primary_nm=data['primary_nm'],
        cases=score(data),
        transfer=reference,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, evaluate())
