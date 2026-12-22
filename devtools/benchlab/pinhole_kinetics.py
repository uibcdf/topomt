"""Replay first exits, visits and transit times on the frozen pinhole graph."""

import argparse
import csv
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

PATCHES = (
    Path(__file__).resolve().parents[2]
    / 'devguide/evidence/dfnd_absorbing_walk_v1/pinhole_patches.tsv'
)
PATCH_SHA = '8ebf3c56b15a9c07fc7490c7a639c2bbe0872aa53233002ad002f2098e32ac0b'
REGIONS = 82
ORIGIN = 54
MOUTHS = ('large', 'small')
SURVIVAL_STEPS = {1, 2, 4, 8, 16, 32, 64, 128, 256, 512}


def moments(interior, boundary, waiting):
    """Solve for exit probabilities and joint exit-weighted times."""
    operator = np.eye(len(interior)) - interior
    hit = np.linalg.solve(operator, boundary)
    return hit, np.linalg.solve(operator, np.asarray(waiting)[:, None] * hit)


def conditional_time(probability, joint_time):
    """Read mean arrival time only for an event of positive probability."""
    return float(joint_time / probability) if probability else None


def _weights():
    if sha256(PATCHES.read_bytes()).hexdigest() != PATCH_SHA:
        raise ValueError('The frozen pinhole patch inventory changed')
    weights = {rule: np.zeros((REGIONS, REGIONS + 2)) for rule in ('equal', 'area')}
    with PATCHES.open(newline='') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            i = int(row['region_i'])
            exterior = row['absorbing_mouth']
            j = REGIONS + MOUTHS.index(exterior) if exterior else int(row['region_j'])
            for rule, matrix in weights.items():
                w = 1.0 if rule == 'equal' else float(row['free_area_nm2'])
                matrix[i, j] += w
                if not exterior:
                    matrix[j, i] += w
    return weights


def _measure(interior, boundary, entries):
    hit, first_moment = moments(interior, boundary, np.ones(REGIONS))
    probabilities = entries @ hit
    times = entries @ first_moment
    origin = np.eye(REGIONS)[ORIGIN]
    operator = np.eye(REGIONS) - interior
    visits = np.linalg.solve(operator.T, entries.T).T
    reaches_origin = visits[:, ORIGIN] / np.linalg.solve(operator, origin)[ORIGIN]
    # At any surviving state, a block of 64 steps retains at most this
    # fraction of its mass. Summing successive blocks bounds the unobserved
    # contribution to the first moment, even if all survivors exit at one mouth.
    block_survival = np.linalg.matrix_power(interior, 64).sum(axis=1).max()
    remaining_mean_bound = 64 / (1 - block_survival)
    surviving = entries.copy()
    never_at_origin = entries.copy()
    hit_origin = never_at_origin[:, ORIGIN].copy()
    never_at_origin[:, ORIGIN] = 0
    escaped = np.zeros_like(probabilities)
    timed = np.zeros_like(times)
    counted_visits = np.zeros_like(visits)
    medians = np.zeros(len(entries), dtype=int)
    samples = {}
    for step in range(1, 32769):
        counted_visits += surviving
        crossed = surviving @ boundary
        escaped += crossed
        timed += step * crossed
        surviving = surviving @ interior
        never_at_origin = never_at_origin @ interior
        hit_origin += never_at_origin[:, ORIGIN]
        never_at_origin[:, ORIGIN] = 0
        tail = surviving.sum(axis=1)
        medians[(medians == 0) & (tail <= 0.5)] = step
        if step in SURVIVAL_STEPS:
            samples[str(step)] = tail.tolist()
        if tail.max() < 1e-13:
            break
    else:
        raise ArithmeticError('The unabsorbed probability exceeds the replay budget')
    time_tail_bound = tail * (step + remaining_mean_bound)
    probability_error = np.max(np.abs(escaped - probabilities), axis=1)
    moment_error = np.max(np.abs(timed - times), axis=1)
    visit_error = np.max(np.abs(counted_visits - visits), axis=1)
    hitting_error = np.abs(reaches_origin - hit_origin)
    if (
        time_tail_bound.max() > 1e-8
        or probability_error.max() > 1e-10
        or moment_error.max() > 1e-8
        or visit_error.max() > 1e-8
        or hitting_error.max() > 1e-10
        or np.max(np.abs(probabilities.sum(axis=1) - 1)) > 1e-10
    ):
        raise ArithmeticError('Harmonic moments and propagated mass disagree')

    return [
        dict(
            exit_probability=dict(zip(MOUTHS, probabilities[i].tolist(), strict=True)),
            mean_steps=float(times[i].sum()),
            exit_mean_steps={
                mouth: conditional_time(p, times[i, j])
                for j, (mouth, p) in enumerate(
                    zip(MOUTHS, probabilities[i], strict=True)
                )
            },
            median_steps=int(medians[i]),
            visit_sum=float(visits[i].sum()),
            reaches_origin=float(np.clip(reaches_origin[i], 0.0, 1.0)),
            survival_samples={s: values[i] for s, values in samples.items()},
            propagation_steps=step,
            tail_probability=float(tail[i]),
            tail_first_moment_bound=float(time_tail_bound[i]),
            max_probability_error=float(probability_error[i]),
            max_time_moment_error=float(moment_error[i]),
            max_visit_error=float(visit_error[i]),
            origin_hitting_error=float(hitting_error[i]),
        )
        for i in range(len(entries))
    ]


def replay() -> dict:
    """Check propagation from the origin and two explicit entry distributions."""
    weights = _weights()
    origin = np.eye(REGIONS)[ORIGIN]
    results = {}
    for rule, matrix in weights.items():
        transition = matrix / matrix.sum(axis=1, keepdims=True)
        names = ['origin', 'entry_large', 'entry_small']
        entrance = matrix[:, REGIONS:].T
        if rule == 'area':
            entrance = np.vstack((entrance, weights['equal'][:, REGIONS:].T))
            names.extend(('uniform_entry_large', 'uniform_entry_small'))
        entries = np.vstack((origin, entrance / entrance.sum(axis=1, keepdims=True)))
        measured = _measure(transition[:, :REGIONS], transition[:, REGIONS:], entries)
        results[rule] = dict(zip(names, measured, strict=True))
    return dict(
        schema='topomt.benchlab.pinhole-kinetics/1',
        patch_sha256=PATCH_SHA,
        clock='jumps including final hull crossing',
        rules=results,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    with args.output.open('x') as stream:
        json.dump(replay(), stream, indent=2, sort_keys=True)
        stream.write('\n')
